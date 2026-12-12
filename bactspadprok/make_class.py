import os
import shutil


class Make_Class:
    """Collects and organizes assembled FASTA files and annotated Prokka outputs."""

    def __init__(self, base_path_input):
        self.base_path = os.path.abspath(os.path.expanduser(base_path_input.strip()))
        self.fasta_dirs_path = os.path.join(self.base_path, "Fasta_Dirs")
        self.fasta_files_path = os.path.join(self.base_path, "Fasta_Files")
        self.prokka_dirs_path = os.path.join(self.base_path, "Prokka_Annotated_Dirs")
        self.prokka_files_path = os.path.join(self.base_path, "Prokka_Annotated_Files")

    def make_spade_files(self, source_filename="contigs.fasta", dry_run=False):
        """Copy assembled contigs (or scaffolds) from each SPAdes folder into Fasta_Files/."""
        if not os.path.isdir(self.fasta_dirs_path):
            print(f"[WARN] SPAdes output directory not found: {self.fasta_dirs_path}")
            return {"copied": [], "missing": []}

        if not dry_run:
            os.makedirs(self.fasta_files_path, exist_ok=True)

        dir_list_local = sorted(
            entry for entry in os.listdir(self.fasta_dirs_path)
            if not entry.startswith(".")
            and os.path.isdir(os.path.join(self.fasta_dirs_path, entry))
        )

        copied_files = []
        missing_files = []

        print("\n[BactSpadProk] Collecting SPAdes assembly FASTA files...")
        for each_dir in dir_list_local:
            source_local = os.path.join(self.fasta_dirs_path, each_dir, source_filename)
            destination_local = os.path.join(self.fasta_files_path, f"{each_dir}.fasta")

            if not os.path.isfile(source_local):
                print(f"  [SKIP] Missing {source_filename} in {each_dir}/")
                missing_files.append(each_dir)
                continue

            if dry_run:
                print(f"  [DRY-RUN] Would copy {source_local} -> {destination_local}")
            else:
                print(f"  Copying {each_dir}.fasta")
                shutil.copy2(src=source_local, dst=destination_local)
            copied_files.append(each_dir)

        print(
            f"[BactSpadProk] SPAdes file collection complete: "
            f"{len(copied_files)} copied, {len(missing_files)} missing."
        )
        return {"copied": copied_files, "missing": missing_files}

    def make_prokka_files(self, extensions=(".gff",), dry_run=False):
        """Copy Prokka annotation outputs (default: .gff) into Prokka_Annotated_Files/."""
        if not os.path.isdir(self.prokka_dirs_path):
            print(f"[WARN] Prokka output directory not found: {self.prokka_dirs_path}")
            return {"copied": [], "missing": []}

        if not dry_run:
            os.makedirs(self.prokka_files_path, exist_ok=True)

        dir_list_local = sorted(
            entry for entry in os.listdir(self.prokka_dirs_path)
            if not entry.startswith(".")
            and os.path.isdir(os.path.join(self.prokka_dirs_path, entry))
        )

        copied_files = []
        missing_files = []

        print("\n[BactSpadProk] Collecting Prokka annotation files...")
        for each_dir in dir_list_local:
            for ext in extensions:
                normalized_ext = ext if ext.startswith(".") else f".{ext}"
                filename_local = f"{each_dir}{normalized_ext}"
                source_local = os.path.join(self.prokka_dirs_path, each_dir, filename_local)
                destination_local = os.path.join(self.prokka_files_path, filename_local)

                if not os.path.isfile(source_local):
                    print(f"  [SKIP] Missing {filename_local} in {each_dir}/")
                    missing_files.append(filename_local)
                    continue

                if dry_run:
                    print(f"  [DRY-RUN] Would copy {source_local} -> {destination_local}")
                else:
                    print(f"  Copying {filename_local}")
                    shutil.copy2(src=source_local, dst=destination_local)
                copied_files.append(filename_local)

        print(
            f"[BactSpadProk] Prokka file collection complete: "
            f"{len(copied_files)} copied, {len(missing_files)} missing."
        )
        return {"copied": copied_files, "missing": missing_files}
