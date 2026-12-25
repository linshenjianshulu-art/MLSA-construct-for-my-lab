from __future__ import annotations

import path_and_cmd, argparse
from pathlib import Path

from utils import win_to_wsl, read_fasta, run_wsl


def main():
    ap = argparse.ArgumentParser(description = "运行iqtree进行距离计算与拓扑")
    ap.add_argument("--input", default = str(path_and_cmd.concatenate_sequence_path / "concatenated_seq.fasta"))
    ap.add_argument("--outgroup", default = True, help = "是否定根，默认将文件最后一个物种定为外群")
    ap.add_argument("--partition", default = str(path_and_cmd.partition_path))
    args = ap.parse_args()

    in_file = Path(args.input)
    if_outgroup = bool(args.outgroup)
    partition_file = Path(args.partition)

    if if_outgroup:
        tmp_record = read_fasta(in_file)
        species = list(tmp_record.keys())
        out_group = species[-1]
        cmd = [
            path_and_cmd.iqtree_BIN,
            "-s", win_to_wsl(in_file),
            "-p", win_to_wsl(partition_file),
            "-m", str(path_and_cmd.IQTREE_MODEL),
            "-B", str(path_and_cmd.IQTREE_BOOTSTRAP),
            "-T", str(path_and_cmd.IQTREE_THREADS),
            "-seed", str(path_and_cmd.IQTREE_SEED),
            "-o", str(out_group)
        ]
        run_wsl(cmd)
    else:
        cmd = [
            path_and_cmd.iqtree_BIN,
            "-s", win_to_wsl(in_file),
            "-p", win_to_wsl(partition_file),
            "-m", str(path_and_cmd.IQTREE_MODEL),
            "-B", str(path_and_cmd.IQTREE_BOOTSTRAP),
            "-T", str(path_and_cmd.IQTREE_THREADS),
            "-seed", str(path_and_cmd.IQTREE_SEED)
        ]
        run_wsl(cmd)

    print("成功建树")


if __name__ == "__main__":
    main()