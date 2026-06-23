import argparse
import random
import struct
from pathlib import Path

def align_up(offset: int) -> int:
    return (offset + 31) & ~31

def simulate_ibdf(
    ibdf_path: Path,
    samples_path: Path,
    n_samples: int,
    n_breakpoints: int,
    checkpoint_interval: int
) -> None:
    # 1. Write companion samples file
    with open(samples_path, "w", encoding="utf-8") as f:
        for i in range(n_samples):
            f.write(f"Sample_{i}\n")

    # 2. Simulate genomic sharing
    data = bytearray(64)  # Placeholder for file header
    
    # Track the active segments: {(p1, p2): cm}
    active_set = {}
    
    # Store block information for position index
    positions = []
    offsets = []
    checkpoints = []

    # Helper to pick a random pair of samples (p1 < p2)
    def pick_random_pair():
        if n_samples < 2:
            return (0, 0)
        p1, p2 = random.sample(range(n_samples), 2)
        return (p1, p2) if p1 < p2 else (p2, p1)

    # Initialize active set with starting segments before step 0
    if n_samples >= 2:
        init_segments = random.randint(max(2, n_samples // 200), max(10, n_samples // 50))
        for _ in range(init_segments):
            pair = pick_random_pair()
            if pair not in active_set:
                active_set[pair] = round(random.uniform(2.0, 25.0), 3)

    # Helper to write primitive arrays with alignment
    def write_array(array_data, typecode, offset_before):
        aligned_offset = align_up(offset_before)
        padding_needed = aligned_offset - offset_before
        data.extend(b"\x00" * padding_needed)
        
        if len(array_data) > 0:
            byte_data = struct.pack(f"<{len(array_data)}{typecode}", *array_data)
            data.extend(byte_data)
            return aligned_offset + len(byte_data)
        return aligned_offset

    for step in range(n_breakpoints):
        bp_pos = (step + 1) * 1000
        block_offset = len(data)
        
        # First block is always a checkpoint; otherwise check interval
        is_checkpoint = (step == 0) or (step % checkpoint_interval == 0)
        
        positions.append(bp_pos)
        offsets.append(block_offset)
        checkpoints.append(is_checkpoint)

        if is_checkpoint:
            # Checkpoint block
            n_pairs = len(active_set)
            # Write block header: type=1, count_a=n_pairs, count_b=0
            data.extend(struct.pack("<III", 1, n_pairs, 0)) # 12 bytes
            
            # Prepare parallel arrays
            cms = []
            p1s = []
            p2s = []
            for (p1, p2), cm in active_set.items():
                cms.append(cm)
                p1s.append(p1)
                p2s.append(p2)
                
            curr_offset = block_offset + 12
            curr_offset = write_array(cms, "f", curr_offset)
            curr_offset = write_array(p1s, "I", curr_offset)
            curr_offset = write_array(p2s, "I", curr_offset)
            
            # Align end of block
            block_end = align_up(curr_offset)
            data.extend(b"\x00" * (block_end - len(data)))

        else:
            # Delta block
            # 1. Decide deletions: remove ~20% of active segments (or at least some)
            dels_to_process = []
            if active_set:
                n_dels = max(1, len(active_set) // 5)
                dels_to_process = random.sample(list(active_set.keys()), min(n_dels, len(active_set)))
                
            # 2. Decide additions: scale additions with sample size (0.1% to 0.5% of samples)
            adds_to_process = {}
            min_adds = max(1, n_samples // 1000)
            max_adds = max(2, n_samples // 200)
            n_adds = random.randint(min_adds, max_adds) if n_samples >= 2 else 0
            
            for _ in range(n_adds):
                pair = pick_random_pair()
                if pair not in active_set and pair not in adds_to_process:
                    cm = round(random.uniform(2.0, 25.0), 3)
                    adds_to_process[pair] = cm

            # Write block header: type=0, count_a=n_adds, count_b=n_dels
            data.extend(struct.pack("<III", 0, len(adds_to_process), len(dels_to_process)))
            
            # Write addition arrays
            add_cms = list(adds_to_process.values())
            add_p1s = [p[0] for p in adds_to_process.keys()]
            add_p2s = [p[1] for p in adds_to_process.keys()]
            
            # Write deletion arrays
            del_cms = [active_set[pair] for pair in dels_to_process]
            del_p1s = [p[0] for p in dels_to_process]
            del_p2s = [p[1] for p in dels_to_process]
            
            curr_offset = block_offset + 12
            curr_offset = write_array(add_cms, "f", curr_offset)
            curr_offset = write_array(add_p1s, "I", curr_offset)
            curr_offset = write_array(add_p2s, "I", curr_offset)
            curr_offset = write_array(del_cms, "f", curr_offset)
            curr_offset = write_array(del_p1s, "I", curr_offset)
            curr_offset = write_array(del_p2s, "I", curr_offset)
            
            # Align end of block
            block_end = align_up(curr_offset)
            data.extend(b"\x00" * (block_end - len(data)))

            # Update active set
            for pair in dels_to_process:
                active_set.pop(pair, None)
            for pair, cm in adds_to_process.items():
                active_set[pair] = cm

    # 3. Write Position Index at the end of the file
    index_offset = len(data)
    for step in range(n_breakpoints):
        bp_pos = positions[step]
        offset = offsets[step]
        is_checkpoint = checkpoints[step]
        
        # Set checkpoint flag (bit 63)
        if is_checkpoint:
            data_offset = 0x8000000000000000 | offset
        else:
            data_offset = offset
            
        data.extend(struct.pack("<QQ", bp_pos, data_offset))

    # 4. Overwrite File Header at offset 0
    header = struct.pack(
        "<I H H Q Q I I 32s",
        0x33444249,             # magic ("IBD3" LE)
        3,                      # version
        0,                      # flags
        n_breakpoints,          # total number of breakpoints
        index_offset,           # offset to position index
        n_samples,              # number of unique sample IDs
        checkpoint_interval,    # checkpoint interval
        b"\x00" * 32            # reserved
    )
    data[0:64] = header

    # Write file
    with open(ibdf_path, "wb") as f:
        f.write(data)

def main():
    parser = argparse.ArgumentParser(description="Simulate genomic IBD sharing and write an IBDF v3 file.")
    parser.add_argument("--samples", type=int, default=20, help="Number of samples to simulate (default: 20)")
    parser.add_argument("--breakpoints", type=int, default=100, help="Number of breakpoints to simulate (default: 100)")
    parser.add_argument("--checkpoint-interval", type=int, default=10, help="Frequency of checkpoints (default: 10)")
    parser.add_argument("--ibdf", type=str, default="synthetic.ibdf", help="Output .ibdf path (default: synthetic.ibdf)")
    parser.add_argument("--samples-file", type=str, default="synthetic.samples", help="Output .samples path (default: synthetic.samples)")
    
    args = parser.parse_args()
    
    ibdf_path = Path(args.ibdf)
    samples_path = Path(args.samples_file)
    
    print(f"Simulating genomic IBD data:")
    print(f"  - Samples: {args.samples}")
    print(f"  - Breakpoints: {args.breakpoints}")
    print(f"  - Checkpoint Interval: {args.checkpoint_interval}")
    
    simulate_ibdf(
        ibdf_path=ibdf_path,
        samples_path=samples_path,
        n_samples=args.samples,
        n_breakpoints=args.breakpoints,
        checkpoint_interval=args.checkpoint_interval
    )
    print(f"\nSuccessfully generated:")
    print(f"  - Binary file: {ibdf_path.absolute()}")
    print(f"  - Samples file: {samples_path.absolute()}")

if __name__ == "__main__":
    main()
