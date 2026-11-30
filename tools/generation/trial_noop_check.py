"""Check that a stage that changes nothing gives the data of the trial
without it.

usage: python3 -B trial_noop_check.py spec_dir out_dir

For every noopNNN.txt of spec_dir (written by trial_cases.py: the
specification specNNN.txt with a stage that changes nothing), out_dir must
hold outNNN.txt (the rows of harness_trial for specNNN.txt) and onoopNNN.txt
(those for noopNNN.txt). The rows must be the same, character for character
(all columns but the last, the stage of enrollment), so that the times agree
bit for bit. Prints the numbers of specifications, rows, rows of patients
enrolled after the cutoff of the stage, and differences.
"""
import glob
import os
import sys


def main():
    spec_dir, out_dir = sys.argv[1], sys.argv[2]
    n_spec = n_rows = n_after = n_bad = 0
    for f in sorted(glob.glob(os.path.join(spec_dir, "noop*.txt"))):
        i = os.path.basename(f)[4:7]
        a = open(os.path.join(out_dir, "out%s.txt" % i)).read().split("\n")
        b = open(os.path.join(out_dir, "onoop%s.txt" % i)).read().split("\n")
        n_spec += 1
        if len(a) != len(b):
            print("spec %s: %d and %d lines" % (i, len(a), len(b)))
            n_bad += 1
            continue
        for x, y in zip(a, b):
            if not x and not y:
                continue
            n_rows += 1
            xs, ys = x.split(), y.split()
            if ys and ys[-1] != "0":
                n_after += 1
            if xs[:-1] != ys[:-1]:
                n_bad += 1
                if n_bad <= 5:
                    print("spec %s differs:\n  %s\n  %s" % (i, x, y))
    print("no-op specifications %d, rows %d, rows after the cutoff %d, "
          "differences %d" % (n_spec, n_rows, n_after, n_bad))


if __name__ == "__main__":
    main()
