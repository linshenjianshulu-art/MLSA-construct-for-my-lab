from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import path_and_cmd, argparse
from utils import win_to_wsl, run_wsl, atomic_open

def mafft_aligned(in_path : Path, out_path : Path) -> None:
    mafft_args = [path_and_cmd.mafft_BIN,
                  *path_and_cmd.mafft_cmd,
                  "--thread", str(path_and_cmd.mafft_threads),
                  win_to_wsl(in_path)
                  ]
    if mafft_args:
        result = run_wsl(mafft_args)
        out_file = out_path / f"{in_path.stem.strip()}_aligned.fasta"
        with atomic_open(out_file, "w", encoding = "utf-8") as fout:
            fout.write(result.stdout)
            print(f"{in_path.name}\tsuccessfully\t>\t{out_file.name}")

def main() -> None:
    ap = argparse.ArgumentParser(description = "使用MAFFT正在对序列进行比对")
    ap.add_argument("--input" , default=str(path_and_cmd.renamed_sequence_path))
    ap.add_argument("--output", default=str(path_and_cmd.mafft_sequence_path))
    ap.add_argument("--threads", type = int, default = None, help = "输入你选择的线程数")
    ap.add_argument("--jobs", type = int, default = None, help = "输入你同时比对的文件")
    args = ap.parse_args()

    if args.threads:
        path_and_cmd.mafft_threads = args.threads

    jobs = args.jobs or path_and_cmd.mafft_jobs
    in_path = Path(args.input)
    out_path = Path(args.output)
    out_path.mkdir(parents = True, exist_ok = True)

    files = sorted(in_path.glob("*_renamed.fasta"))
    if not files:
        raise SystemExit(f"{in_path}文档里没有找到文件")
    tasks = [(fp, out_path) for fp in files]
    error : list[tuple[str, Exception]] = []
    with ThreadPoolExecutor(max_workers = max(1, min(jobs, len(tasks)))) as executor:
        works = {executor.submit(mafft_aligned, in_path, out_path): in_path for in_path, out_path in tasks}
        for work in works:
            try:
                work.result()
            except Exception as e:
                error.append((works[work].name, e))
        for name, e in error:
            print(f"[FAIL]:{name}:\t{e}")
            if error:
                raise SystemExit(1)

if __name__ == "__main__":
    main()