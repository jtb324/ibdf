import struct
import tempfile
from pathlib import Path
import pytest

import ibdf

def create_mock_ibdf(ibdf_path: Path, samples_path: Path) -> None:
    # 1. Write companion samples file
    with open(samples_path, "w", encoding="utf-8") as f:
        f.write("S0\nS1\nS2\nS3\n")

    # 2. Build the binary data
    # Start with a placeholder for the 64-byte file header
    data = bytearray(64)

    # Helper to calculate aligned offsets
    def align_up(x):
        return (x + 31) & ~31

    # Block 0 (Checkpoint, bp_pos=100, index=0)
    # Start offset: 64
    block0_offset = 64
    # Block Header: type=1, count_a=2 (n_pairs), count_b=0
    data.extend(struct.pack("<III", 1, 2, 0))  # 12 bytes. End=76
    
    # cm array (float32): starts at align_up(76) = 96
    data.extend(b"\x00" * (96 - len(data)))
    data.extend(struct.pack("<ff", 10.5, 15.2))  # 8 bytes. End=104
    
    # p1 array (uint32): starts at align_up(104) = 128
    data.extend(b"\x00" * (128 - len(data)))
    data.extend(struct.pack("<II", 0, 2))  # 8 bytes. End=136
    
    # p2 array (uint32): starts at align_up(136) = 160
    data.extend(b"\x00" * (160 - len(data)))
    data.extend(struct.pack("<II", 1, 3))  # 8 bytes. End=168
    
    # Align end of block to 32 bytes: align_up(168) = 192
    data.extend(b"\x00" * (192 - len(data)))

    # Block 1 (Delta, bp_pos=200, index=1)
    # Start offset: 192
    block1_offset = 192
    # Block Header: type=0, count_a=1 (adds), count_b=1 (dels)
    data.extend(struct.pack("<III", 0, 1, 1))  # 12 bytes. End=204
    
    # add_cm array (float32): starts at align_up(204) = 224
    data.extend(b"\x00" * (224 - len(data)))
    data.extend(struct.pack("<f", 8.1))  # 4 bytes. End=228
    
    # add_p1 array (uint32): starts at align_up(228) = 256
    data.extend(b"\x00" * (256 - len(data)))
    data.extend(struct.pack("<I", 0))  # 4 bytes. End=260
    
    # add_p2 array (uint32): starts at align_up(260) = 288
    data.extend(b"\x00" * (288 - len(data)))
    data.extend(struct.pack("<I", 2))  # 4 bytes. End=292
    
    # del_cm array (float32): starts at align_up(292) = 320
    data.extend(b"\x00" * (320 - len(data)))
    data.extend(struct.pack("<f", 15.2))  # 4 bytes. End=324
    
    # del_p1 array (uint32): starts at align_up(324) = 352
    data.extend(b"\x00" * (352 - len(data)))
    data.extend(struct.pack("<I", 2))  # 4 bytes. End=356
    
    # del_p2 array (uint32): starts at align_up(356) = 384
    data.extend(b"\x00" * (384 - len(data)))
    data.extend(struct.pack("<I", 3))  # 4 bytes. End=388
    
    # Align end of block to 32 bytes: align_up(388) = 416
    data.extend(b"\x00" * (416 - len(data)))

    # Block 2 (Delta, bp_pos=300, index=2)
    # Start offset: 416
    block2_offset = 416
    # Block Header: type=0, count_a=0 (adds), count_b=1 (dels)
    data.extend(struct.pack("<III", 0, 0, 1))  # 12 bytes. End=428
    
    # add arrays are empty (0 elements), but alignment rules are evaluated
    # add_cm offset starts at align_up(428) = 448
    # add_p1 offset starts at align_up(448 + 0) = 448
    # add_p2 offset starts at align_up(448 + 0) = 448
    # del_cm offset starts at align_up(448 + 0) = 448
    data.extend(b"\x00" * (448 - len(data)))
    data.extend(struct.pack("<f", 10.5))  # 4 bytes. End=452
    
    # del_p1 offset starts at align_up(452) = 480
    data.extend(b"\x00" * (480 - len(data)))
    data.extend(struct.pack("<I", 0))  # 4 bytes. End=484
    
    # del_p2 offset starts at align_up(484) = 512
    data.extend(b"\x00" * (512 - len(data)))
    data.extend(struct.pack("<I", 1))  # 4 bytes. End=516
    
    # Align end of block to 32 bytes: align_up(516) = 544
    data.extend(b"\x00" * (544 - len(data)))

    # Block 3 (Checkpoint, bp_pos=400, index=3)
    # Start offset: 544
    block3_offset = 544
    # Block Header: type=1, count_a=1 (n_pairs), count_b=0
    data.extend(struct.pack("<III", 1, 1, 0))  # 12 bytes. End=556
    
    # cm array starts at align_up(556) = 576
    data.extend(b"\x00" * (576 - len(data)))
    data.extend(struct.pack("<f", 8.1))  # 4 bytes. End=580
    
    # p1 array starts at align_up(580) = 608
    data.extend(b"\x00" * (608 - len(data)))
    data.extend(struct.pack("<I", 0))  # 4 bytes. End=612
    
    # p2 array starts at align_up(612) = 640
    data.extend(b"\x00" * (640 - len(data)))
    data.extend(struct.pack("<I", 2))  # 4 bytes. End=644
    
    # Align end of block to 32 bytes: align_up(644) = 672
    data.extend(b"\x00" * (672 - len(data)))

    # Position Index (starts at 672)
    index_offset = len(data)  # 672
    # Entry 0 (checkpoint): bp_pos=100, offset=block0_offset (64)
    data.extend(struct.pack("<QQ", 100, 0x8000000000000000 | block0_offset))
    # Entry 1 (delta): bp_pos=200, offset=block1_offset (192)
    data.extend(struct.pack("<QQ", 200, block1_offset))
    # Entry 2 (delta): bp_pos=300, offset=block2_offset (416)
    data.extend(struct.pack("<QQ", 300, block2_offset))
    # Entry 3 (checkpoint): bp_pos=400, offset=block3_offset (544)
    data.extend(struct.pack("<QQ", 400, 0x8000000000000000 | block3_offset))

    # Overwrite File Header at offset 0
    header = struct.pack(
        "<I H H Q Q I I 32s",
        0x33444249,          # magic ("IBD3")
        3,                   # version
        0,                   # flags
        4,                   # n_positions
        index_offset,        # index_offset (672)
        4,                   # n_samples
        3,                   # checkpoint_interval
        b"\x00" * 32         # reserved
    )
    data[0:64] = header

    # Write to file
    with open(ibdf_path, "wb") as f:
        f.write(data)


def test_sequential_reading():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        # 1. Test standard iteration over lines (text mode)
        with ibdf.open(ibdf_file, "r") as f:
            lines = list(f)
            assert len(lines) == 3
            # Segment 1: (2, 3) from 100 to 200, cm 15.2
            assert lines[0] == "S2\tS3\t100\t200\t15.200000\n"
            # Segment 2: (0, 1) from 100 to 300, cm 10.5
            assert lines[1] == "S0\tS1\t100\t300\t10.500000\n"
            # Segment 3: (0, 2) from 200 to 400, cm 8.1
            assert lines[2] == "S0\tS2\t200\t400\t8.100000\n"

        # 2. Test standard iteration in binary mode
        with ibdf.open(ibdf_file, "rb") as f:
            lines_bytes = list(f)
            assert len(lines_bytes) == 3
            assert lines_bytes[0] == b"S2\tS3\t100\t200\t15.200000\n"
            assert lines_bytes[1] == b"S0\tS1\t100\t300\t10.500000\n"
            assert lines_bytes[2] == b"S0\tS2\t200\t400\t8.100000\n"


def test_direct_parser_iter():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        # Verify parser properties and direct segment iteration
        with open(samples_file, "r") as sf:
            sample_names = [line.strip() for line in sf]

        parser = ibdf.IbdfParser(ibdf_file, sample_names=sample_names)
        assert parser.n_positions == 4
        assert parser.n_samples == 4
        assert parser.checkpoint_interval == 3

        segments = list(parser.iter_segments())
        assert len(segments) == 3
        
        assert segments[0].sample1 == "S2"
        assert segments[0].sample2 == "S3"
        assert segments[0].start_bp == 100
        assert segments[0].end_bp == 200
        assert segments[0].cm == pytest.approx(15.2)

        assert segments[1].sample1 == "S0"
        assert segments[1].sample2 == "S1"
        assert segments[1].start_bp == 100
        assert segments[1].end_bp == 300
        assert segments[1].cm == pytest.approx(10.5)

        assert segments[2].sample1 == "S0"
        assert segments[2].sample2 == "S2"
        assert segments[2].start_bp == 200
        assert segments[2].end_bp == 400
        assert segments[2].cm == pytest.approx(8.1)
        
        parser.close()


def test_without_samples_file():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test_no_samples.ibdf"
        # No samples file written
        
        create_mock_ibdf(ibdf_file, tmp_path / "dummy.samples")  # Write samples elsewhere

        # Without resolved sample names, we should yield integer sample IDs
        with ibdf.open(ibdf_file, "r") as f:
            lines = list(f)
            assert len(lines) == 3
            assert lines[0] == "2\t3\t100\t200\t15.200000\n"
            assert lines[1] == "0\t1\t100\t300\t10.500000\n"
            assert lines[2] == "0\t2\t200\t400\t8.100000\n"


def test_seeking_by_index():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        with ibdf.open(ibdf_file, "r") as f:
            # 1. Seek to block index 1 (starts at position 200)
            f.seek_index(1)
            # Active set at start of index 1 (bp_pos=200):
            # Checkpoint 0 was loaded: S0-S1 (start=100), S2-S3 (start=100).
            # No intermediate deltas, so active set has S0-S1 and S2-S3.
            # Next block is delta block 1 (deletes S2-S3, adds S0-S2).
            # Thus, reading from here should yield:
            # - S2-S3 (deleted at 200)
            # - S0-S1 (deleted at 300)
            # - S0-S2 (ends at 400)
            lines = list(f)
            assert len(lines) == 3
            assert lines[0] == "S2\tS3\t100\t200\t15.200000\n"
            assert lines[1] == "S0\tS1\t100\t300\t10.500000\n"
            assert lines[2] == "S0\tS2\t200\t400\t8.100000\n"

            # 2. Seek to block index 2 (starts at position 300)
            f.seek_index(2)
            # Replay checkpoint 0, then delta 1.
            # Active set before index 2: S0-S1 (start=100), S0-S2 (start=200).
            # Delta 2 deletes S0-S1 at 300.
            # Thus, reading from here should yield S0-S1 (deleted at 300) and S0-S2 (ends at 400).
            lines = list(f)
            assert len(lines) == 2
            assert lines[0] == "S0\tS1\t100\t300\t10.500000\n"
            assert lines[1] == "S0\tS2\t200\t400\t8.100000\n"

            # 3. Seek to block index 3 (starts at position 400 - Checkpoint block)
            f.seek_index(3)
            # Checkpoint 3 replaces active set with S0-S2 (starts at 400).
            # Active set: S0-S2 (start=400).
            # Replay will yield S0-S2 ending at last position (400).
            lines = list(f)
            assert len(lines) == 1
            assert lines[0] == "S0\tS2\t400\t400\t8.100000\n"

            # 4. Seek to 0 (reset)
            f.seek(0)
            lines = list(f)
            assert len(lines) == 3


def test_seeking_by_position():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        with ibdf.open(ibdf_file, "r") as f:
            # seek_position(250) should resolve to block index 1 (since 200 <= 250 < 300)
            f.seek_position(250)
            lines = list(f)
            assert len(lines) == 3
            assert lines[0] == "S2\tS3\t100\t200\t15.200000\n"

            # seek_position(300) resolves to block index 2
            f.seek_position(300)
            lines = list(f)
            assert len(lines) == 2
            assert lines[0] == "S0\tS1\t100\t300\t10.500000\n"


def test_read_by_sizes():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        with ibdf.open(ibdf_file, "r") as f:
            # Read exact chunk sizes
            chunk1 = f.read(5)
            assert chunk1 == "S2\tS3"
            
            chunk2 = f.read(10)
            assert chunk2 == "\t100\t200\t1"
            
            # Read remaining line
            line_rem = f.readline()
            assert line_rem == "5.200000\n"
            
            # Read rest of file
            rest = f.read()
            assert rest == "S0\tS1\t100\t300\t10.500000\nS0\tS2\t200\t400\t8.100000\n"


def test_iter_breakpoints():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "test.ibdf"
        samples_file = tmp_path / "test.samples"

        create_mock_ibdf(ibdf_file, samples_file)

        with ibdf.open(ibdf_file, "r") as f:
            # Check positions property
            assert f.positions == [100, 200, 300, 400]
            assert f.current_position == 100

            # Seeking should update current_position
            f.seek_position(300)
            assert f.current_position == 300

            # Reset back to start
            f.seek(0)
            assert f.current_position == 100

            # Iterate breakpoint-by-breakpoint
            breakpoints = list(f.iter_breakpoints())
            assert len(breakpoints) == 4

            # Breakpoint 0 (100): Checkpoint with 2 active pairs
            bp0, active0 = breakpoints[0]
            assert bp0 == 100
            assert len(active0) == 2
            d0 = {(s.sample1, s.sample2): (s.start_bp, s.cm) for s in active0}
            assert d0[("S0", "S1")][1] == pytest.approx(10.5)
            assert d0[("S2", "S3")][1] == pytest.approx(15.2)

            # Breakpoint 1 (200): Delta (adds S0-S2, deletes S2-S3)
            bp1, active1 = breakpoints[1]
            assert bp1 == 200
            assert len(active1) == 2
            d1 = {(s.sample1, s.sample2): (s.start_bp, s.cm) for s in active1}
            assert ("S2", "S3") not in d1
            assert d1[("S0", "S2")][1] == pytest.approx(8.1)
            assert d1[("S0", "S1")][1] == pytest.approx(10.5)

            # Breakpoint 2 (300): Delta (deletes S0-S1)
            bp2, active2 = breakpoints[2]
            assert bp2 == 300
            assert len(active2) == 1
            d2 = {(s.sample1, s.sample2): (s.start_bp, s.cm) for s in active2}
            assert ("S0", "S1") not in d2
            assert d2[("S0", "S2")][1] == pytest.approx(8.1)

            # Breakpoint 3 (400): Checkpoint (S0-S2 active)
            bp3, active3 = breakpoints[3]
            assert bp3 == 400
            assert len(active3) == 1
            d3 = {(s.sample1, s.sample2): (s.start_bp, s.cm) for s in active3}
            assert d3[("S0", "S2")][1] == pytest.approx(8.1)
