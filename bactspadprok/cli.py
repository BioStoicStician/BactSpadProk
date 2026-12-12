import argparse
import os
import shlex
import shutil
import sys

from bactspadprok import __version__
from bactspadprok.make_class import Make_Class
from bactspadprok.prokka_annotator_class import Prokka_Annotator_Class
from bactspadprok.spades_assembler import Spades_Assembler_Class


def _parse_extra_args(raw_value):
    return shlex.split(raw_value) if raw_value else []


def _add_spades_args(parser):
    parser.add_argument(
        "-b", "--base-path",
        default=None,
        help="Workspace directory containing Fastq_Dirs/ (omit for interactive prompt).",
    )
    parser.add_argument(
        "-s", "--splitter",
        default=None,
        help="Delimiter used to derive sample prefix from each FASTQ folder name (e.g. '_').",
    )
    parser.add_argument(
        "-t", "--threads",
        type=int,
        default=4,
        help="Number of CPU threads for SPAdes (default: 4).",
    )
    parser.add_argument(
        "-m", "--memory",
        type=int,
        default=None,
        help="RAM limit in GB passed to SPAdes (-m).",
    )
    parser.add_argument(
        "--no-careful",
        action="store_true",
        help="Disable SPAdes --careful mismatch-reduction mode.",
    )
    parser.add_argument(
        "--use-scaffolds",
        action="store_true",
        help="Collect scaffolds.fasta instead of contigs.fasta into Fasta_Files/.",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip samples that already have assembled contigs.fasta.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned SPAdes commands without executing them.",
    )
    parser.add_argument(
        "--spades-extra",
        default="",
        help="Additional quoted flags passed directly to spades.py (e.g. '--isolate').",
    )


def _add_prokka_args(parser):
    parser.add_argument(
        "-b", "--base-path",
        default=None,
        help="Workspace directory containing Fasta_Files/ (omit for interactive prompt).",
    )
    parser.add_argument(
        "-s", "--splitter",
        default=None,
        help="Delimiter used to derive sample prefix from FASTA filenames (default: '.fasta').",
    )
    parser.add_argument(
        "-c", "--cpus",
        type=int,
        default=4,
        help="Number of CPUs for Prokka (default: 4).",
    )
    parser.add_argument(
        "-k", "--kingdom",
        default="Bacteria",
        choices=["Archaea", "Bacteria", "Mitochondria", "Viruses"],
        help="Annotation kingdom for Prokka (default: Bacteria).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Pass --force to Prokka to overwrite existing output folders.",
    )
    parser.add_argument(
        "--extensions",
        default=".gff",
        help="Comma-separated Prokka output extensions to collect (default: '.gff', e.g. '.gff,.gbk,.faa').",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip samples that already have an annotated .gff file.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned Prokka commands without executing them.",
    )
    parser.add_argument(
        "--prokka-extra",
        default="",
        help="Additional quoted flags passed directly to prokka (e.g. '--compliant').",
    )


def run_assemble(args):
    splitter = args.splitter if args.base_path is None else (args.splitter or "")
    spades_executor_object = Spades_Assembler_Class(
        base_path=args.base_path,
        splitter_string=splitter,
        threads=args.threads,
        memory=args.memory,
        careful=not args.no_careful,
        skip_existing=args.skip_existing,
        dry_run=args.dry_run,
        extra_args=_parse_extra_args(args.spades_extra),
    )
    summary = spades_executor_object.assemble()
    spades_maker_object = Make_Class(spades_executor_object.base_genome_data_directory_path_global)
    source_file = "scaffolds.fasta" if args.use_scaffolds else "contigs.fasta"
    spades_maker_object.make_spade_files(source_filename=source_file, dry_run=args.dry_run)
    return 1 if summary["failed"] else 0


def run_annotate(args):
    splitter = args.splitter if args.base_path is None else (args.splitter or ".fasta")
    prokka_executor_object = Prokka_Annotator_Class(
        base_path=args.base_path,
        splitter_string=splitter,
        cpus=args.cpus,
        kingdom=args.kingdom,
        force=args.force,
        skip_existing=args.skip_existing,
        dry_run=args.dry_run,
        extra_args=_parse_extra_args(args.prokka_extra),
    )
    summary = prokka_executor_object.prokka_annotate()
    prokka_maker_object = Make_Class(prokka_executor_object.base_genome_data_directory_path_global)
    extensions = tuple(ext.strip() for ext in args.extensions.split(",") if ext.strip())
    prokka_maker_object.make_prokka_files(extensions=extensions, dry_run=args.dry_run)
    return 1 if summary["failed"] else 0


def run_full_pipeline(args):
    spades_executor_object = Spades_Assembler_Class(
        base_path=args.base_path,
        splitter_string=args.spades_splitter if args.base_path is None else (args.spades_splitter or ""),
        threads=args.threads,
        memory=args.memory,
        careful=not args.no_careful,
        skip_existing=args.skip_existing,
        dry_run=args.dry_run,
        extra_args=_parse_extra_args(args.spades_extra),
    )
    asm_summary = spades_executor_object.assemble()
    base_dir = spades_executor_object.base_genome_data_directory_path_global

    maker_object = Make_Class(base_dir)
    source_file = "scaffolds.fasta" if args.use_scaffolds else "contigs.fasta"
    maker_object.make_spade_files(source_filename=source_file, dry_run=args.dry_run)

    prokka_executor_object = Prokka_Annotator_Class(
        base_path=base_dir,
        splitter_string=args.prokka_splitter or ".fasta",
        cpus=args.threads,
        kingdom=args.kingdom,
        force=args.force,
        skip_existing=args.skip_existing,
        dry_run=args.dry_run,
        extra_args=_parse_extra_args(args.prokka_extra),
    )
    if args.dry_run and not os.path.isdir(prokka_executor_object.fasta_files_directory_path):
        print("\n[BactSpadProk DRY-RUN] Planned Prokka annotation commands (after SPAdes assembly):")
        for idx, prefix in enumerate(asm_summary["succeeded"], start=1):
            fasta_path = os.path.join(prokka_executor_object.fasta_files_directory_path, f"{prefix}.fasta")
            out_dir = os.path.join(prokka_executor_object.prokka_dirs_directory_path, prefix)
            cmd = shlex.join(prokka_executor_object._build_command(prefix, out_dir, fasta_path))
            print(f"  [{idx}/{len(asm_summary['succeeded'])}] {cmd}")
        ann_summary = {"succeeded": asm_summary["succeeded"], "skipped": [], "failed": []}
    else:
        ann_summary = prokka_executor_object.prokka_annotate()

    extensions = tuple(ext.strip() for ext in args.extensions.split(",") if ext.strip())
    maker_object.make_prokka_files(extensions=extensions, dry_run=args.dry_run)

    return 1 if (asm_summary["failed"] or ann_summary["failed"]) else 0


def run_check(args):
    print(f"BactSpadProk v{__version__} :: Environment Check")
    print("-" * 50)
    print(f"Python     : {sys.version.split()[0]}")
    spades_bin = shutil.which("spades.py")
    prokka_bin = shutil.which("prokka")
    print(f"spades.py  : {spades_bin if spades_bin else 'NOT FOUND on PATH'}")
    print(f"prokka     : {prokka_bin if prokka_bin else 'NOT FOUND on PATH'}")

    if args.base_path:
        base_dir = os.path.abspath(os.path.expanduser(args.base_path))
        print(f"\nWorkspace  : {base_dir}")
        for folder in (
            "Fastq_Dirs",
            "Fasta_Dirs",
            "Fasta_Files",
            "Prokka_Annotated_Dirs",
            "Prokka_Annotated_Files",
        ):
            full = os.path.join(base_dir, folder)
            status = "EXISTS" if os.path.isdir(full) else "not created yet"
            print(f"  {folder:<24} : {status}")

    return 0 if (spades_bin and prokka_bin) else 1


def build_parser():
    parser = argparse.ArgumentParser(
        prog="bactspadprok",
        description="BactSpadProk: Automated batch prokaryotic genome assembly (SPAdes) and annotation (Prokka).",
    )
    parser.add_argument(
        "-V", "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    p_asm = subparsers.add_parser(
        "assemble",
        help="Batch assemble paired-end FASTQ directories using SPAdes and collect FASTAs.",
    )
    _add_spades_args(p_asm)
    p_asm.set_defaults(func=run_assemble)

    p_ann = subparsers.add_parser(
        "annotate",
        help="Batch annotate assembled FASTA genomes using Prokka and collect GFF/GBK outputs.",
    )
    _add_prokka_args(p_ann)
    p_ann.set_defaults(func=run_annotate)

    p_run = subparsers.add_parser(
        "run",
        help="Run the complete end-to-end SPAdes assembly + Prokka annotation pipeline.",
    )
    p_run.add_argument(
        "-b", "--base-path",
        default=None,
        help="Workspace directory containing Fastq_Dirs/ (omit for interactive prompt).",
    )
    p_run.add_argument(
        "--spades-splitter",
        default="",
        help="Delimiter to extract sample name from Fastq_Dirs/ subfolder names.",
    )
    p_run.add_argument(
        "--prokka-splitter",
        default=".fasta",
        help="Delimiter to extract sample name from FASTA filenames (default: '.fasta').",
    )
    p_run.add_argument(
        "-t", "--threads",
        type=int,
        default=4,
        help="CPU threads/CPUs for both SPAdes and Prokka (default: 4).",
    )
    p_run.add_argument(
        "-m", "--memory",
        type=int,
        default=None,
        help="RAM limit in GB for SPAdes (-m).",
    )
    p_run.add_argument(
        "--no-careful",
        action="store_true",
        help="Disable SPAdes --careful mode.",
    )
    p_run.add_argument(
        "--use-scaffolds",
        action="store_true",
        help="Collect scaffolds.fasta instead of contigs.fasta.",
    )
    p_run.add_argument(
        "-k", "--kingdom",
        default="Bacteria",
        choices=["Archaea", "Bacteria", "Mitochondria", "Viruses"],
        help="Annotation kingdom for Prokka (default: Bacteria).",
    )
    p_run.add_argument(
        "--force",
        action="store_true",
        help="Pass --force to Prokka to overwrite existing output directories.",
    )
    p_run.add_argument(
        "--extensions",
        default=".gff",
        help="Comma-separated Prokka output extensions to collect (default: '.gff').",
    )
    p_run.add_argument(
        "--skip-existing",
        action="store_true",
        help="Resume interrupted runs by skipping already-completed samples.",
    )
    p_run.add_argument(
        "--dry-run",
        action="store_true",
        help="Preview all SPAdes and Prokka commands without executing them.",
    )
    p_run.add_argument("--spades-extra", default="", help="Extra quoted flags for spades.py.")
    p_run.add_argument("--prokka-extra", default="", help="Extra quoted flags for prokka.")
    p_run.set_defaults(func=run_full_pipeline)

    p_chk = subparsers.add_parser(
        "check",
        help="Verify SPAdes, Prokka, and workspace directory setup.",
    )
    p_chk.add_argument(
        "-b", "--base-path",
        default=None,
        help="Optional workspace directory to inspect.",
    )
    p_chk.set_defaults(func=run_check)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        sys.exit(args.func(args))
    except (FileNotFoundError, EnvironmentError) as exc:
        print(f"\n[BactSpadProk ERROR] {exc}", file=sys.stderr)
        sys.exit(1)


def assemble_entry(argv=None):
    parser = argparse.ArgumentParser(
        prog="bactspadprok-assemble",
        description="BactSpadProk standalone SPAdes batch assembler.",
    )
    _add_spades_args(parser)
    args = parser.parse_args(argv)
    try:
        sys.exit(run_assemble(args))
    except (FileNotFoundError, EnvironmentError) as exc:
        print(f"\n[BactSpadProk ERROR] {exc}", file=sys.stderr)
        sys.exit(1)


def annotate_entry(argv=None):
    parser = argparse.ArgumentParser(
        prog="bactspadprok-annotate",
        description="BactSpadProk standalone Prokka batch annotator.",
    )
    _add_prokka_args(parser)
    args = parser.parse_args(argv)
    try:
        sys.exit(run_annotate(args))
    except (FileNotFoundError, EnvironmentError) as exc:
        print(f"\n[BactSpadProk ERROR] {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
