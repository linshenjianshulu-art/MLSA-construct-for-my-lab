from __future__ import annotations

from pathlib import Path
import path_and_cmd, argparse, os
from utils import win_to_wsl, run_wsl, validate_raw_seq, read_fasta

def trimal_trimmed(in_path : Path, out_path : Path) -> None:
    html_out = out_path.parent / f'{in_path.stem}_trimmed.html'
    tmp = out_path.with_name(out_path.name + ".tmp")
    tsv_path = path_and_cmd.trimmed_sequence_path / 'trimmed_lens.tsv'
    trimal_cmd = [path_and_cmd.trimal_BIN,
                  "-in", win_to_wsl(in_path),
                  "-out", win_to_wsl(tmp),
                  "-automated1",
                  "-htmlout", win_to_wsl(html_out)
            ]
    run_wsl(trimal_cmd)
    rec = read_fasta(tmp)
    length = validate_raw_seq(rec)
    for name, seq in length:
        with open(tsv_path, "a", encoding = "utf-8") as f:
            f.write(f"{out_path.stem}\t{name}\t{seq}\n")
    os.replace(tmp, out_path)
    print(f"trimmed {in_path.stem}\tsuccessfully\t->\t{html_out.stem}")

def main() -> None:
    ap = argparse.ArgumentParser(description="使用trimAl进行多序列修剪")
    ap.add_argument("--input", default = str(path_and_cmd.mafft_sequence_path))
    ap.add_argument("--output", default = str(path_and_cmd.trimmed_sequence_path))
    args = ap.parse_args()

    print("正在使用trimAl修建比对好的序列......")
    in_path = Path(args.input)
    out_path = Path(args.output)
    out_path.mkdir(parents = True, exist_ok = True)

    files = sorted(in_path.glob("*.fasta"))
    if not files:
        raise SystemExit(f"{in_path}文档里没有找到文件")
    for file in files:
        out_file = out_path / f"{file.stem}_trimmed.fasta"
        try:
            trimal_trimmed(file, out_file)
        except Exception as e:
            print(f"[FAIL] {file.name} : {e}")
            raise


if __name__ == "__main__":
    main()