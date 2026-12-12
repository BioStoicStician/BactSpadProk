import os
import shlex
import shutil
import subprocess
import time


class Prokka_Annotator_Class:
    """Batch prokaryotic genome annotator powered by Prokka."""

    FASTA_EXTENSIONS = (".fasta", ".fa", ".fna")

    def __init__(
        self,
        base_path=None,
        splitter_string=None,
        cpus=4,
        kingdom="Bacteria",
        force=False,
        skip_existing=False,
        dry_run=False,
        extra_args=None,
    ):
        if base_path is None:
            raw_input_path = input(
                "Please enter your genome data directory path (base path): "
            ).strip()
            base_path = raw_input_path.split("$%$")[0].strip()

        if splitter_string is None:
            splitter_string = input(
                "Please enter prefix splitter (default '.fasta' uses full filename stem): "
            ).strip()
            if not splitter_string:
                splitter_string = ".fasta"

        self.base_genome_data_directory_path_global = os.path.abspath(
            os.path.expanduser(base_path)
        )
        self.splitter_string = splitter_string
        self.cpus = int(cpus)
        self.kingdom = kingdom
        self.force = bool(force)
        self.skip_existing = bool(skip_existing)
        self.dry_run = bool(dry_run)
        self.extra_args = list(extra_args) if extra_args else []

        self.fasta_files_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Fasta_Files"
        )
        self.prokka_dirs_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Prokka_Annotated_Dirs"
        )
        self.prokka_files_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Prokka_Annotated_Files"
        )

    def _extract_prefix(self, filename_local):
        if self.splitter_string and self.splitter_string in filename_local:
            prefix_local = filename_local.split(self.splitter_string, 1)[0]
            if prefix_local:
                return prefix_local
        return os.path.splitext(filename_local)[0]

    def _build_command(self, sample_prefix, output_dir_path, fasta_full_path):
        cmd = [
            "prokka",
            "--prefix", sample_prefix,
            "--strain", sample_prefix,
            "--kingdom", self.kingdom,
            "--cpus", str(self.cpus),
            "--outdir", output_dir_path,
        ]
        if self.force:
            cmd.append("--force")
        if self.extra_args:
            cmd.extend(self.extra_args)
        cmd.append(fasta_full_path)
        return cmd

    def prokka_annotate(self):
        """Run Prokka annotation across every FASTA file inside Fasta_Files/."""
        if not os.path.isdir(self.fasta_files_directory_path):
            raise FileNotFoundError(
                f"FASTA input directory not found: {self.fasta_files_directory_path}\n"
                "Expected assembled genomes inside <base_path>/Fasta_Files/*.fasta"
            )

        if not self.dry_run and shutil.which("prokka") is None:
            raise EnvironmentError(
                "prokka was not found on PATH. "
                "Activate your bioinformatics Conda environment (e.g. `conda activate bactspadprok`)."
            )

        if not self.dry_run:
            os.makedirs(self.prokka_dirs_directory_path, exist_ok=True)
            os.makedirs(self.prokka_files_directory_path, exist_ok=True)

        fasta_file_list = sorted(
            f for f in os.listdir(self.fasta_files_directory_path)
            if not f.startswith(".")
            and os.path.isfile(os.path.join(self.fasta_files_directory_path, f))
            and f.lower().endswith(self.FASTA_EXTENSIONS)
        )

        if not fasta_file_list:
            print(f"[WARN] No FASTA files found inside {self.fasta_files_directory_path}")
            return {"succeeded": [], "skipped": [], "failed": []}

        summary = {"succeeded": [], "skipped": [], "failed": []}
        total_files = len(fasta_file_list)

        for index, each_fasta_file in enumerate(fasta_file_list, start=1):
            sample_prefix = self._extract_prefix(each_fasta_file)
            output_dir_path = os.path.join(self.prokka_dirs_directory_path, sample_prefix)
            expected_gff = os.path.join(output_dir_path, f"{sample_prefix}.gff")

            if self.skip_existing and os.path.isfile(expected_gff):
                print(
                    f"[SKIP] ({index}/{total_files}) '{sample_prefix}' already annotated."
                )
                summary["skipped"].append(sample_prefix)
                continue

            fasta_full_path = os.path.join(self.fasta_files_directory_path, each_fasta_file)
            command_list = self._build_command(sample_prefix, output_dir_path, fasta_full_path)
            terminal_command_local = shlex.join(command_list)

            print("=" * 85)
            print(f"  BACTSPADPROK :: PROKKA ANNOTATION  [{index}/{total_files}]")
            print(f"  FASTA File    : {each_fasta_file}")
            print(f"  Sample Prefix : {sample_prefix}")
            print(f"  Command       : {terminal_command_local}")
            print("=" * 85)

            if self.dry_run:
                summary["succeeded"].append(sample_prefix)
                continue

            start_time = time.time()
            result = subprocess.run(command_list, check=False)
            elapsed = time.time() - start_time

            if result.returncode == 0:
                print(f"[OK] Annotation finished for '{sample_prefix}' in {elapsed:.1f}s")
                summary["succeeded"].append(sample_prefix)
            else:
                print(
                    f"[ERROR] Prokka exited with code {result.returncode} "
                    f"for '{sample_prefix}' ({elapsed:.1f}s)"
                )
                summary["failed"].append(sample_prefix)

        print(
            f"\n[BactSpadProk] Prokka batch summary: "
            f"{len(summary['succeeded'])} succeeded, "
            f"{len(summary['skipped'])} skipped, "
            f"{len(summary['failed'])} failed."
        )
        return summary
