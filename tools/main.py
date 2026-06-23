import tempfile
from pathlib import Path

import ibdf
from tests.test_reader import create_mock_ibdf

def main():
    print("=== IBDF Reader Example ===")
    
    # We will generate a mock IBDF file to demonstrate the library in action.
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ibdf_file = tmp_path / "example.ibdf"
        samples_file = tmp_path / "example.samples"
        
        # Write mock data
        create_mock_ibdf(ibdf_file, samples_file)
        
        print(f"Mock IBDF file written to: {ibdf_file}")
        print(f"Mock samples file written to: {samples_file}\n")
        
        # --- 1. Standard File-Like Usage (text mode) ---
        print("--- 1. Iterating over TSV lines (text mode) ---")
        with ibdf.open(ibdf_file, "r") as f:
            for line in f:
                print(f"Line: {line.strip()}")
        print()
        
        # --- 2. High-Performance Direct Object Parser ---
        print("--- 2. Reading structured IbdSegments directly (no TSV parsing overhead) ---")
        parser = ibdf.IbdfParser(ibdf_file)
        # We can resolve sample names by passing them to the parser if wanted:
        # parser.sample_names = ["S0", "S1", "S2", "S3"]
        for segment in parser.iter_segments():
            print(f"Segment: {segment}")
        print()
        
        # --- 3. Genomic Seeking ---
        print("--- 3. Bounded-Replay seeking to position 300 ---")
        # Reuse the open file wrapper
        with ibdf.open(ibdf_file, "r") as f:
            f.seek_position(300)
            print("Successfully seeked to position 300. Reading remaining lines:")
            for line in f:
                print(f"Line: {line.strip()}")


if __name__ == "__main__":
    main()
