"""Work Package 1: short-read vs closed-assembly distortion audit.

NOT RUN in the current results. It needs an assembler and an aligner that are
not installed in this environment, and installing them was out of scope, so
nothing downstream depends on it and no figure reports it.

What it would do, for isolates that have both a closed assembly and public
Illumina reads for the same BioSample:
  1. assemble the reads (SPAdes or Shovill)
  2. run the same feature extraction on the draft and on the closed assembly
  3. report the three failure modes separately
       a. beta-lactamase copy-number collapse: closed count vs draft count
       b. upstream context truncation: bla genes within 500 bp of a contig edge
       c. porin ORF fragmentation: a porin split across two contigs

Why it cannot be faked from what is already here: a draft assembly has to be
built from the reads. Comparing a closed genome against some other isolate's
draft, or against a contig set chopped up in software, would not measure what
short-read assembly actually does to these loci.

Run `python scripts/02b_paired_sr_lr_audit.py --check` to see what is missing.
"""
import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

REQUIRED = {
    "spades.py": "assemble Illumina reads into a draft (or shovill)",
    "blastn": "locate bla and porin genes in the draft, which carries no PGAP annotation",
    "fasterq-dump": "fetch the Illumina runs from SRA (sra-tools)",
}


def check():
    print("tool availability for the paired short-read / long-read audit:\n")
    missing = []
    for tool, why in REQUIRED.items():
        path = shutil.which(tool)
        print(f"  {tool:16s} {'found: ' + path if path else 'MISSING':50s}  {why}")
        if not path:
            missing.append(tool)
    print()
    if missing:
        print(f"missing {len(missing)} of {len(REQUIRED)} tools, so this audit cannot run.")
        print("install them in a conda environment (see environment.yml, commented block)")
        print("and re-run. Until then work package 1 is reported as not done, not as a")
        print("null result.")
        return 1
    print("all tools present; the audit can be implemented against them.")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true",
                    help="report which external tools are missing and exit")
    args = ap.parse_args()
    if args.check:
        return check()
    print(__doc__)
    print("\nrefusing to run: see --check for the missing tools.")
    return check()


if __name__ == "__main__":
    sys.exit(main())
