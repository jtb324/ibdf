import array
import bisect
import io
import struct
from pathlib import Path
from typing import Generator, NamedTuple, Self

from .utils import align_up


class IbdSegment(NamedTuple):
    sample1: str | int
    sample2: str | int
    breakpoint: int
    start_bp: int
    end_bp: int
    cm: float


# type aliases
IbdSegmentGenerator = Generator[IbdSegment, None, None]

ActivateSegments = tuple[(int, list[IbdSegment])]


class IbdfFile:
    """
    Core parser and file-like adapter for Identity-by-Descent Binary
    Format (IBDF v3) files.

    Parameters
    ----------
    filename : str or Path, optional
        The path to the binary IBDF file. Either `filename` or `fileobj`
        must be provided.

    fileobj : io.IOBase, optional
        An open file-like object containing the binary IBDF stream.

    sample_names : list of str, optional
        The resolved names for sample indices. If None, numeric IDs
        are returned.

    mode : str, default "segments"
        The mode to open the file with. "segments" sets the default
        iterator to yield IbdSegment objects. "r", "rt", or "rb"
        enables standard file-like TSV streaming (text/binary).

    Raises
    ------
    ValueError
        If neither `filename` nor `fileobj` is provided.
        If the file magic bytes are invalid.
        If the file version is not 3.
        If the index or header is truncated.
    """

    def __init__(
        self,
        filename: str | Path | None = None,
        fileobj: io.IOBase | None = None,
        sample_names: list[str] | None = None,
        mode: str = "segments",
    ):
        # case where the user passed a filename as a string or a Path object
        if filename is not None:
            self.filehandle = open(filename, "rb")
            self._close_file = True
        # case where the user passed a stream
        elif fileobj:
            self.filehandle = fileobj
            self._close_file = False
        else:
            raise ValueError(
                "User is expected to provided either a filename or an input stream"
            )

        self.sample_names = sample_names
        # active_segments maps: (p1, p2) -> (resolved_sample1, resolved_sample2, start_bp, cm)
        self.active_segments: dict[
            tuple[int, int], tuple[str | int, str | int, int, float]
        ] = {}
        self.current_block_index = 0

        self.mode = mode
        self._binary = "b" in mode
        # Initialize stream/leftover state if configured in file-like mode
        if self.mode in ("rt", "rb", "r"):
            self._reset_stream_state()

        # Read and validate File Header (always 64 bytes)
        self.filehandle.seek(0)
        header_data = self.filehandle.read(64)
        if len(header_data) < 64:
            self.close()
            raise ValueError("Invalid IBDF file: header is too short")

        (
            magic,
            version,
            flags,
            n_positions,
            index_offset,
            n_samples,
            checkpoint_interval,
            _,
        ) = struct.unpack("<I H H Q Q I I 32s", header_data)

        if magic != 0x33444249:  # "IBD3" in Little-Endian
            self.close()
            raise ValueError(f"Invalid magic: {hex(magic)} (expected 0x33444249)")
        if version != 3:
            self.close()
            raise ValueError(f"Unsupported IBDF version: {version}")
        if flags != 0:
            self.close()
            raise ValueError(f"Unsupported flags: {flags}")
        # set the total number fo breakpoints in the file
        self.n_positions = n_positions
        self.index_offset = index_offset
        # set the total number of samples in the file
        self.n_samples = n_samples
        # set the number of breakpoitns between each checkpoint
        self.checkpoint_interval = checkpoint_interval

        # Load Position Index
        self.filehandle.seek(self.index_offset)
        index_bytes = self.filehandle.read(self.n_positions * 16)
        if len(index_bytes) < self.n_positions * 16:
            self.close()
            raise ValueError("Position index is truncated")

        self._positions: list[int] = []
        self._offsets: list[int] = []
        self._checkpoints: list[bool] = []

        for i in range(self.n_positions):
            bp_pos, data_offset = struct.unpack(
                "<Q Q", index_bytes[i * 16 : (i + 1) * 16]
            )
            is_checkpoint = (data_offset & 0x8000000000000000) != 0
            offset = data_offset & 0x7FFFFFFFFFFFFFFF
            self._positions.append(bp_pos)
            self._offsets.append(offset)
            self._checkpoints.append(is_checkpoint)

    @property
    def positions(self) -> list[int]:
        """
        Return the list of all genomic breakpoint positions in the file.

        Returns
        -------
        list of int
            All genomic breakpoint positions stored in the index.
        """
        return self._positions

    @property
    def current_position(self) -> int | None:
        """
        Return the base-pair position of the next block to be parsed.

        Returns
        -------
        int or None
            The current base-pair position, or None if EOF or index empty.
        """
        if self.current_block_index < self.n_positions:
            return self._positions[self.current_block_index]
        return self._positions[-1] if self._positions else None

    def _parse_block(self, block_index: int) -> tuple[int, tuple]:
        """
        Read a block header and its aligned parallel arrays.

        Parameters
        ----------
        block_index : int
            The 0-based index of the block to parse.

        Returns
        -------
        block_type : int
            The block type code (1 for Checkpoint block, 0 for Delta block).

        arrays : tuple
            For checkpoint blocks, a tuple of (cm_arr, p1_arr, p2_arr).
            For delta blocks, a tuple of (add_cm, add_p1, add_p2,
            del_cm, del_p1, del_p2).

        Raises
        ------
        ValueError
            If the block header or parallel array is truncated, or if
            an unknown block type is encountered.
        """

        assert self.filehandle

        offset = self._offsets[block_index]
        self.filehandle.seek(offset)
        header_data = self.filehandle.read(12)
        if len(header_data) < 12:
            raise ValueError(f"Block {block_index} header is truncated")

        block_type, count_a, count_b = struct.unpack("<I I I", header_data)

        def read_array(typecode: str, start_offset: int, count: int) -> array.array:
            arr = array.array(typecode)
            if count > 0:
                self.filehandle.seek(start_offset)
                byte_size = count * 4
                data = self.filehandle.read(byte_size)
                if len(data) < byte_size:
                    raise ValueError(f"Array at offset {start_offset} is truncated")
                arr.frombytes(data)
            return arr

        if block_type == 1:
            # Checkpoint block: count_a = n_pairs, count_b = 0
            n_pairs = count_a
            cm_offset = align_up(offset + 12)
            p1_offset = align_up(cm_offset + n_pairs * 4)
            p2_offset = align_up(p1_offset + n_pairs * 4)

            cm_arr = read_array("f", cm_offset, n_pairs)
            p1_arr = read_array("I", p1_offset, n_pairs)
            p2_arr = read_array("I", p2_offset, n_pairs)
            return block_type, (cm_arr, p1_arr, p2_arr)

        elif block_type == 0:
            # Delta block: count_a = n_adds, count_b = n_dels
            n_adds = count_a
            n_dels = count_b

            add_cm_offset = align_up(offset + 12)
            add_p1_offset = align_up(add_cm_offset + n_adds * 4)
            add_p2_offset = align_up(add_p1_offset + n_adds * 4)

            del_cm_offset = align_up(add_p2_offset + n_adds * 4)
            del_p1_offset = align_up(del_cm_offset + n_dels * 4)
            del_p2_offset = align_up(del_p1_offset + n_dels * 4)

            add_cm = read_array("f", add_cm_offset, n_adds)
            add_p1 = read_array("I", add_p1_offset, n_adds)
            add_p2 = read_array("I", add_p2_offset, n_adds)

            del_cm = read_array("f", del_cm_offset, n_dels)
            del_p1 = read_array("I", del_p1_offset, n_dels)
            del_p2 = read_array("I", del_p2_offset, n_dels)
            return block_type, (add_cm, add_p1, add_p2, del_cm, del_p1, del_p2)
        else:
            raise ValueError(f"Unknown block type: {block_type}")

    def iter_segments(self) -> IbdSegmentGenerator:
        """
        Yield reconstructed segments sequentially from the current
        block index.

        Yields
        ------
        IbdSegment
            The next reconstructed IBD segment containing sample
            names/IDs, genomic span, and genetic length.
        """
        while self.current_block_index < self.n_positions:
            bp_pos = self._positions[self.current_block_index]
            block_type, arrays = self._parse_block(self.current_block_index)

            if block_type == 1:
                # Checkpoint block: arrays = (cm, p1, p2)
                cm_arr, p1_arr, p2_arr = arrays
                new_pairs = {
                    (p1_arr[j], p2_arr[j]): cm_arr[j] for j in range(len(cm_arr))
                }

                # 1. Any segment active but not in this checkpoint has ended
                ended_pairs = []
                for pair in list(self.active_segments.keys()):
                    if pair not in new_pairs:
                        s1, s2, start_bp, cm = self.active_segments[pair]
                        yield IbdSegment(s1, s2, bp_pos, start_bp, bp_pos, cm)
                        ended_pairs.append(pair)
                for pair in ended_pairs:
                    del self.active_segments[pair]

                # 2. Any pair in checkpoint not in active_segments has started
                for pair, cm in new_pairs.items():
                    if pair not in self.active_segments:
                        p1, p2 = pair
                        s1 = (
                            self.sample_names[p1]
                            if (self.sample_names and p1 < len(self.sample_names))
                            else p1
                        )
                        s2 = (
                            self.sample_names[p2]
                            if (self.sample_names and p2 < len(self.sample_names))
                            else p2
                        )
                        self.active_segments[pair] = (s1, s2, bp_pos, cm)

            elif block_type == 0:
                # Delta block: arrays = (add_cm, add_p1, add_p2, del_cm, del_p1, del_p2)
                add_cm, add_p1, add_p2, del_cm, del_p1, del_p2 = arrays

                # Process deletions
                for j in range(len(del_cm)):
                    pair = (del_p1[j], del_p2[j])
                    if pair in self.active_segments:
                        s1, s2, start_bp, cm = self.active_segments[pair]
                        yield IbdSegment(s1, s2, bp_pos, start_bp, bp_pos, cm)
                        del self.active_segments[pair]

                # Process additions
                for j in range(len(add_cm)):
                    p1 = add_p1[j]
                    p2 = add_p2[j]
                    pair = (p1, p2)
                    s1 = (
                        self.sample_names[p1]
                        if (self.sample_names and p1 < len(self.sample_names))
                        else p1
                    )
                    s2 = (
                        self.sample_names[p2]
                        if (self.sample_names and p2 < len(self.sample_names))
                        else p2
                    )
                    self.active_segments[pair] = (s1, s2, bp_pos, add_cm[j])

            self.current_block_index += 1

        # At EOF, any remaining active segments end at the last breakpoint
        if self.active_segments and self.n_positions > 0:
            final_bp = self._positions[-1]
            for pair, (s1, s2, start_bp, cm) in list(self.active_segments.items()):
                yield IbdSegment(s1, s2, final_bp, start_bp, final_bp, cm)
            self.active_segments.clear()

    def __iter__(self) -> Self:
        """
        Initialize and return the iterator instance.

        If the file is opened in standard segment mode, it resets the
        active segment iterator. If opened in a file-like mode ('r',
        'rt', 'rb'), it acts as a standard stream iterator without
        resetting the internal file position.

        Returns
        -------
        Self
            The IbdfFile instance itself.
        """
        if self.mode in ("rt", "rb", "r"):
            pass
        else:
            self._active_iterator = self.iter_segments()
        return self

    def __next__(self) -> IbdSegment | str | bytes:
        """
        Return the next item from the iterator.

        If the file is opened in a file-like mode ('r', 'rt', 'rb'),
        this returns the next TSV-formatted line (either as a string
        or bytes). If opened in segment mode, it yields the next
        reconstructed `IbdSegment` object.

        Returns
        -------
        IbdSegment or str or bytes
            The next segment object or formatted TSV line from the file.

        Raises
        ------
        StopIteration
            When there are no more segments or lines left to read.
        """
        if self.mode in ("rt", "rb", "r"):
            line = self.readline()
            if not line:
                raise StopIteration
            return line
        else:
            try:
                return next(self._active_iterator)
            except StopIteration:
                raise

    def to_dicts(self) -> list[dict]:
        """
        Consume the rest of the stream and return segments as a list
        of dictionaries.

        Returns
        -------
        list of dict
            A list of dictionary representations of each segment, suitable for JSON
            serialization or DataFrame construction.
        """
        return [
            {
                "sample1": seg.sample1,
                "sample2": seg.sample2,
                "breakpoint": seg.breakpoint,
                "start_bp": seg.start_bp,
                "end_bp": seg.end_bp,
                "cm": seg.cm,
            }
            for seg in self.iter_segments()
        ]

    def iter_breakpoints(self) -> Generator[ActivateSegments, None, None]:
        """
        Yield active IBD sharing segments at each physical genomic breakpoint sequentially.

        Yields
        ------
        bp_pos : int
            The genomic base-pair position of the current breakpoint.
        active_segments : list of IbdSegment
            All segment sharing paths active at this position, where the `end_bp` of
            each segment is set to the current `bp_pos`.
        """
        while self.current_block_index < self.n_positions:
            bp_pos = self._positions[self.current_block_index]
            block_type, arrays = self._parse_block(self.current_block_index)

            if block_type == 1:
                cm_arr, p1_arr, p2_arr = arrays
                new_pairs = {
                    (p1_arr[j], p2_arr[j]): cm_arr[j] for j in range(len(cm_arr))
                }

                # Process removals
                ended_pairs = [
                    pair for pair in self.active_segments if pair not in new_pairs
                ]
                for pair in ended_pairs:
                    del self.active_segments[pair]

                # Process additions
                for pair, cm in new_pairs.items():
                    if pair not in self.active_segments:
                        p1, p2 = pair
                        s1 = (
                            self.sample_names[p1]
                            if (self.sample_names and p1 < len(self.sample_names))
                            else p1
                        )
                        s2 = (
                            self.sample_names[p2]
                            if (self.sample_names and p2 < len(self.sample_names))
                            else p2
                        )
                        self.active_segments[pair] = (s1, s2, bp_pos, cm)

            elif block_type == 0:
                add_cm, add_p1, add_p2, del_cm, del_p1, del_p2 = arrays

                # Process deletions
                for j in range(len(del_cm)):
                    self.active_segments.pop((del_p1[j], del_p2[j]), None)

                # Process additions
                for j in range(len(add_cm)):
                    p1 = add_p1[j]
                    p2 = add_p2[j]
                    pair = (p1, p2)
                    s1 = (
                        self.sample_names[p1]
                        if (self.sample_names and p1 < len(self.sample_names))
                        else p1
                    )
                    s2 = (
                        self.sample_names[p2]
                        if (self.sample_names and p2 < len(self.sample_names))
                        else p2
                    )
                    self.active_segments[pair] = (s1, s2, bp_pos, add_cm[j])

            # Resolve active set as a list of IbdSegment classes
            resolved_active = [
                IbdSegment(s1, s2, bp_pos, start_bp, bp_pos, cm)
                for (s1, s2, start_bp, cm) in self.active_segments.values()
            ]

            yield bp_pos, resolved_active
            self.current_block_index += 1

    def _replay_block(self, block_index: int) -> None:
        """
        Parse a block and update the active segments tracking dict without yielding segments.

        This is used internally to quickly rebuild the parser state during seeks.

        Parameters
        ----------
        block_index : int
            The index of the block to parse and replay.
        """
        bp_pos = self._positions[block_index]
        block_type, arrays = self._parse_block(block_index)
        if block_type == 1:
            cm_arr, p1_arr, p2_arr = arrays
            self.active_segments.clear()
            for j in range(len(cm_arr)):
                p1 = p1_arr[j]
                p2 = p2_arr[j]
                s1 = (
                    self.sample_names[p1]
                    if (self.sample_names and p1 < len(self.sample_names))
                    else p1
                )
                s2 = (
                    self.sample_names[p2]
                    if (self.sample_names and p2 < len(self.sample_names))
                    else p2
                )
                self.active_segments[(p1, p2)] = (s1, s2, bp_pos, cm_arr[j])
        elif block_type == 0:
            add_cm, add_p1, add_p2, del_cm, del_p1, del_p2 = arrays
            for j in range(len(del_cm)):
                self.active_segments.pop((del_p1[j], del_p2[j]), None)
            for j in range(len(add_cm)):
                p1 = add_p1[j]
                p2 = add_p2[j]
                s1 = (
                    self.sample_names[p1]
                    if (self.sample_names and p1 < len(self.sample_names))
                    else p1
                )
                s2 = (
                    self.sample_names[p2]
                    if (self.sample_names and p2 < len(self.sample_names))
                    else p2
                )
                self.active_segments[(p1, p2)] = (s1, s2, bp_pos, add_cm[j])

    def __enter__(self) -> Self:
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        """Close the resource when it is not longer being used. Used by the context manager."""
        if self.filehandle and self._close_file:
            self.filehandle.close()
            self.filehandle = None

    def seek_index(self, index: int) -> None:
        """
        Seek to the block at the given index, replaying state from the nearest checkpoint block.

        Parameters
        ----------
        index : int
            The 0-based index of the target block. Must be between 0 and `n_positions`.

        Raises
        ------
        IndexError
            If `index` is less than 0 or greater than `n_positions`.
        """
        if index < 0 or index > self.n_positions:
            raise IndexError(f"Index {index} out of bounds (0 to {self.n_positions})")

        if index == self.n_positions:
            self.active_segments.clear()
            self.current_block_index = self.n_positions
            return

        # Scan backward from target index to find the nearest checkpoint block
        checkpoint_index = -1
        for i in range(index, -1, -1):
            if self._checkpoints[i]:
                checkpoint_index = i
                break

        if checkpoint_index == -1:
            checkpoint_index = 0

        # Replay checkpoint and all subsequent deltas up to index
        self._replay_block(checkpoint_index)
        for i in range(checkpoint_index + 1, index):
            self._replay_block(i)

        self.current_block_index = index
        if self.mode in ("rt", "rb", "r"):
            self._reset_stream_state()

    def seek_position(self, bp_pos: int) -> None:
        """
        Seek to the block at or immediately before the given base-pair genomic position.

        Parameters
        ----------
        bp_pos : int
            Genomic base-pair position.
        """
        index = bisect.bisect_right(self._positions, bp_pos) - 1
        if index < 0:
            index = 0
        self.seek_index(index)

    def close(self) -> None:
        """
        Close the underlying binary file descriptor if opened by this parser instance.
        """
        if self.filehandle and self._close_file:
            self.filehandle.close()
            self.filehandle = None

    @property
    def closed(self) -> bool:
        return self.filehandle is None

    def _reset_stream_state(self) -> None:
        self._segment_generator = self.iter_segments()
        self._leftover = b"" if self._binary else ""

    def _next_line(self) -> str | bytes | None:
        """
        Fetch the next segment from the parser and format it as a TSV line.

        Returns
        -------
        str or bytes or None
            The TSV formatted line, or None if StopIteration is reached.
        """
        try:
            seg = next(self._segment_generator)
            line = f"{seg.sample1}\t{seg.sample2}\t{seg.start_bp}\t{seg.end_bp}\t{seg.cm:.6f}\n"
            return line.encode("utf-8") if self._binary else line
        except StopIteration:
            return None

    def read(self, size: int = -1) -> str | bytes:
        """
        Read at most `size` characters or bytes from the line-oriented TSV stream.

        Parameters
        ----------
        size : int, default -1
            The maximum number of characters (text mode) or bytes (binary mode) to read.
            If negative or omitted, reads until EOF.

        Returns
        -------
        str or bytes
            The requested TSV text or raw binary data.

        Raises
        ------
        io.UnsupportedOperation
            If the file was not opened in a file-like mode (e.g. `mode="segments"`).
        """
        if not hasattr(self, "_leftover"):
            raise io.UnsupportedOperation(
                "read() is only supported in file-like modes ('r', 'rt', 'rb')."
            )

        if size is None or size < 0:
            chunks = []
            if self._leftover:
                chunks.append(self._leftover)
                self._leftover = b"" if self._binary else ""
            while True:
                line = self._next_line()
                if line is None:
                    break
                chunks.append(line)
            return (b"" if self._binary else "").join(chunks)

        # Read a specific number of characters/bytes
        chunks = []
        bytes_needed = size

        if self._leftover:
            if len(self._leftover) >= bytes_needed:
                ret = self._leftover[:bytes_needed]
                self._leftover = self._leftover[bytes_needed:]
                return ret
            else:
                chunks.append(self._leftover)
                bytes_needed -= len(self._leftover)
                self._leftover = b"" if self._binary else ""

        while bytes_needed > 0:
            line = self._next_line()
            if line is None:
                break
            if len(line) >= bytes_needed:
                chunks.append(line[:bytes_needed])
                self._leftover = line[bytes_needed:]
                bytes_needed = 0
            else:
                chunks.append(line)
                bytes_needed -= len(line)

        return (b"" if self._binary else "").join(chunks)

    def readline(self) -> str | bytes:
        """
        Read a single TSV formatted line from the stream.

        Returns
        -------
        str or bytes
            A single line of text or bytes, including the newline character,
            or empty string/bytes at EOF.

        Raises
        ------
        io.UnsupportedOperation
            If the file was not opened in a file-like mode (e.g. `mode="segments"`).
        """
        if not hasattr(self, "_leftover"):
            raise io.UnsupportedOperation(
                "readline() is only supported in file-like modes ('r', 'rt', 'rb')."
            )

        if self._leftover:
            # Search for a newline in our existing leftover data
            newline_idx = self._leftover.find(b"\n" if self._binary else "\n")
            if newline_idx != -1:
                ret = self._leftover[: newline_idx + 1]
                self._leftover = self._leftover[newline_idx + 1 :]
                return ret
            else:
                # No newline in leftover. Read next line and combine.
                next_l = self._next_line()
                if next_l is None:
                    ret = self._leftover
                    self._leftover = b"" if self._binary else ""
                    return ret
                combined = self._leftover + next_l
                newline_idx = combined.find(b"\n" if self._binary else "\n")
                ret = combined[: newline_idx + 1]
                self._leftover = combined[newline_idx + 1 :]
                return ret
        else:
            next_l = self._next_line()
            if next_l is None:
                return b"" if self._binary else ""
            return next_l

    def seek(self, offset: int, whence: int = 0) -> int:
        """
        Reposition the stream offset.

        Only seeking to the beginning of the file (offset 0, whence 0)
        is supported.

        Parameters
        ----------
        offset : int
            Must be 0.
        whence : int, default 0
            Must be 0.

        Returns
        -------
        int
            The new stream position (always 0).

        Raises
        ------
        io.UnsupportedOperation
            If `offset` or `whence` is non-zero (since arbitrary byte
            seeking is unsupported).
        """
        if offset == 0 and whence == 0:
            self.seek_index(0)
            return 0
        raise io.UnsupportedOperation(
            "Arbitrary byte seeking is not supported. Use seek_position or seek(0)."
        )

    def tell(self) -> int:
        """
        Return the current stream position. Not supported.

        Raises
        ------
        io.UnsupportedOperation
            Always raised, as arbitrary byte offset tracking is not supported.
        """
        raise io.UnsupportedOperation("tell is not supported on this stream.")
