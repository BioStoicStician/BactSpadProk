import os
import re
import shlex
import shutil
import subprocess
import time


class Spades_Assembler_Class:
    """Batch paired-end NGS de novo genome assembler powered by SPAdes."""

    FASTQ_EXTENSIONS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

    def __init__(
        self,
        base_path=None,
        splitter_string=None,
        threads=4,
        memory=None,
        careful=True,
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
                "Please enter sample prefix splitter (leave blank to use full folder name): "
            )

        self.base_genome_data_directory_path_global = os.path.abspath(
            os.path.expanduser(base_path)
        )
        self.splitter_string = splitter_string
        self.threads = int(threads)
        self.memory = int(memory) if memory is not None else None
        self.careful = bool(careful)
        self.skip_existing = bool(skip_existing)
        self.dry_run = bool(dry_run)
        self.extra_args = list(extra_args) if extra_args else []

        self.fastq_dirs_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Fastq_Dirs"
        )
        self.fasta_dirs_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Fasta_Dirs"
        )
        self.fasta_files_directory_path = os.path.join(
            self.base_genome_data_directory_path_global, "Fasta_Files"
        )

    def _extract_sample_name(self, folder_name_local):
        if self.splitter_string and self.splitter_string in folder_name_local:
            prefix_local = folder_name_local.split(self.splitter_string, 1)[0]
            if prefix_local:
                return prefix_local
        return folder_name_local

    def _detect_paired_reads(self, sample_dir_path):
        candidates = sorted(
            f for f in os.listdir(sample_dir_path)
            if not f.startswith(".")
            and os.path.isfile(os.path.join(sample_dir_path, f))
            and f.lower().endswith(self.FASTQ_EXTENSIONS)
        )

        r_1_local = ""
        r_2_local = ""

        r1_pattern = re.compile(r"(?:^|[_\-.])R?1(?:[_\-.]|\.f)", re.IGNORECASE)
        r2_pattern = re.compile(r"(?:^|[_\-.])R?2(?:[_\-.]|\.f)", re.IGNORECASE)

        for filename_local in candidates:
            if not r_1_local and ("R1" in filename_local or r1_pattern.search(filename_local)):
                r_1_local = filename_local
            elif not r_2_local and ("R2" in filename_local or r2_pattern.search(filename_local)):
                r_2_local = filename_local

        if (not r_1_local or not r_2_local) and len(candidates) == 2:
            r_1_local, r_2_local = candidates[0], candidates[1]

        return r_1_local, r_2_local

    def _build_command(self, r1_path, r2_path, output_dir_path):
        cmd = [
            "spades.py",
            "-1", r1_path,
            "-2", r2_path,
            "-t", str(self.threads),
        ]
        if self.memory is not None:
            cmd.extend(["-m", str(self.memory)])
        if self.careful:
            cmd.append("--careful")
        if self.extra_args:
            cmd.extend(self.extra_args)
        cmd.extend(["-o", output_dir_path])
        return cmd

    def assemble(self):
        """Run SPAdes assembly across every paired-end sample folder inside Fastq_Dirs/."""
        if not os.path.isdir(self.fastq_dirs_directory_path):
            raise FileNotFoundError(
                f"FASTQ input directory not found: {self.fastq_dirs_directory_path}\n"
                "Expected structure: <base_path>/Fastq_Dirs/<sample_folder>/*_R1*.fastq.gz"
            )

        if not self.dry_run and shutil.which("spades.py") is None:
            raise EnvironmentError(
                "spades.py was not found on PATH. "
                "Activate your bioinformatics Conda environment (e.g. `conda activate bactspadprok`)."
            )

        if not self.dry_run:
            os.makedirs(self.fasta_dirs_directory_path, exist_ok=True)
            os.makedirs(self.fasta_files_directory_path, exist_ok=True)

        dir_list_local = sorted(
            entry for entry in os.listdir(self.fastq_dirs_directory_path)
            if not entry.startswith(".")
            and os.path.isdir(os.path.join(self.fastq_dirs_directory_path, entry))
        )

        if not dir_list_local:
            print(f"[WARN] No sample directories found inside {self.fastq_dirs_directory_path}")
            return {"succeeded": [], "skipped": [], "failed": []}

        summary = {"succeeded": [], "skipped": [], "failed": []}
        dir_count_local = len(dir_list_local)

        for dir_index_local, each_dir_local in enumerate(dir_list_local, start=1):
            sample_dir_path = os.path.join(self.fastq_dirs_directory_path, each_dir_local)
            r_1_local, r_2_local = self._detect_paired_reads(sample_dir_path)

            if not r_1_local or not r_2_local:
                print(
                    f"[WARN] Skipping '{each_dir_local}': could not detect paired R1/R2 FASTQ files."
                )
                summary["failed"].append(each_dir_local)
                continue

            extraction_dir_name_local = self._extract_sample_name(each_dir_local)
            extraction_dir_path_local = os.path.join(
                self.fasta_dirs_directory_path, extraction_dir_name_local
            )

            expected_contigs = os.path.join(extraction_dir_path_local, "contigs.fasta")
            if self.skip_existing and os.path.isfile(expected_contigs):
                print(
                    f"[SKIP] ({dir_index_local}/{dir_count_local}) "
                    f"'{extraction_dir_name_local}' already assembled."
                )
                summary["skipped"].append(extraction_dir_name_local)
                continue

            r1_full_path = os.path.join(sample_dir_path, r_1_local)
            r2_full_path = os.path.join(sample_dir_path, r_2_local)
            command_list = self._build_command(r1_full_path, r2_full_path, extraction_dir_path_local)
            terminal_command_local = shlex.join(command_list)

            print("=" * 85)
            print(f"  BACTSPADPROK :: SPAdes ASSEMBLY  [{dir_index_local}/{dir_count_local}]")
            print(f"  Sample Folder : {each_dir_local}")
            print(f"  Output Prefix : {extraction_dir_name_local}")
            print(f"  Read 1 (R1)   : {r_1_local}")
            print(f"  Read 2 (R2)   : {r_2_local}")
            print(f"  Command       : {terminal_command_local}")
            print("=" * 85)

            if self.dry_run:
                summary["succeeded"].append(extraction_dir_name_local)
                continue

            start_time = time.time()
            result = subprocess.run(command_list, check=False)
            elapsed = time.time() - start_time

            if result.returncode == 0:
                print(f"[OK] Assembly finished for '{extraction_dir_name_local}' in {elapsed:.1f}s")
                summary["succeeded"].append(extraction_dir_name_local)
            else:
                print(
                    f"[ERROR] SPAdes exited with code {result.returncode} "
                    f"for '{extraction_dir_name_local}' ({elapsed:.1f}s)"
                )
                summary["failed"].append(extraction_dir_name_local)

        print(
            f"\n[BactSpadProk] SPAdes batch summary: "
            f"{len(summary['succeeded'])} succeeded, "
            f"{len(summary['skipped'])} skipped, "
            f"{len(summary['failed'])} failed."
        )
        return summary
