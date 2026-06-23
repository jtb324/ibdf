import ibdf


def run_profiling():
    ibdf_file = "*.ibdf"
    samples_file = "*.samples"

    with ibdf.open(ibdf_file, "r", sample_file=samples_file) as fh:
        counter = 1
        for bp, active_segments in fh.iter_breakpoints():
            print(bp)
            print(len(active_segments))
            if counter > 1000:
                break
            counter += 1


if __name__ == "__main__":
    run_profiling()
