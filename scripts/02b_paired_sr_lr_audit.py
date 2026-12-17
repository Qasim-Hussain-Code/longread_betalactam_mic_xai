"""What short reads do to these loci, next to the closed genome."""
# needs SPAdes, BLAST and sra-tools
# usage: python scripts/02b_paired_sr_lr_audit.py --check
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
        print("and re-run. Until then this audit is reported as not done, not as a")
        print("null result.")
        return 1
    print("all tools present, so the audit can be built against them.")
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
