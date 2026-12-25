from __future__ import annotations

from pathlib import Path
import re, argparse, path_and_cmd
from utils import read_fasta, validate_raw_seq

from utils import atomic_open

_STRAIN_RE = re.compile(r"(?:type\s+)?(?:strain|isolate)\s+(.+)$", re.I)
_STOP = {
    "chromosome", "complete", "genome", "ribosomal", "rna", "rrna", "gene",
    "partial", "cds", "type", "sequence", "dna", "strain", "for", "16s",
    "gyrb", "rpob", "trpb", "subsp", "subsp.", "dna-directed", "tryptophan",
    "gyrase", "isolate"
}

def quit_str(your_strain : str) -> str:
    """"去掉字符串最后的所有英文"""
    your_strain = your_strain[:-1]
    if your_strain[-1].isdigit():
        return your_strain
    else:
        return quit_str(your_strain)

def strain_retrieve(nam : str) -> str | None:
    """获取菌株名称，返回字符串"""
    raw_search = _STRAIN_RE.search(nam)
    if not raw_search:
        pass
    token : list[str] = []
    for k in str(raw_search.group(1)).split():
        k = k.strip(".,()")
        if k.lower() in _STOP:
            break
        token.append(k)
        if len(token) >= 3:
            break
    species_num = token[-1]
    if not species_num[-1].isdigit():
        token[-1] = quit_str(species_num)
    return "_".join(token) if token else None

def species_retrieve(nam : str) -> tuple[str, str | None]:
    """获取菌株的属和种，返回元组（species，菌株名称或者acc号）"""
    nam = nam.strip()
    nam_lst = nam.split()
    if len(nam_lst) == 1:
        return nam_lst[0], None
    acc = nam.split(":")[0]
    genu = nam_lst[1]
    lower_lst = [i.lower() for i in nam_lst]
    if "subsp." in lower_lst:
        idx = lower_lst.index("subsp.")
        first_name = lower_lst[2]
        subsp = lower_lst[idx + 1]
        if not subsp:
            raise ValueError(f"{genu} {first_name}没有找到亚种")
        species = f"{genu}_{subsp}"
    else:
        species = f"{genu}_{lower_lst[2]}"
    return species, strain_retrieve(nam) or acc

def rename_program(in_path: Path, out_path: Path) -> tuple[dict[str, str], list[tuple[str, str | None]]]:
    """获取最终的名字序列对照字典，如dict["new_name","seq"];以及获取名字映射表，如list[tuple(str,str)]"""
    raw_records = read_fasta(in_path)
    map_tsv : list[tuple[str, str | None]] = []
    new_records : dict[str, str | None] = {}
    for old_name in raw_records:
        if not old_name:
            raise ValueError(f"文档{in_path}里菌株不完整，请检查")
        name_map = species_retrieve(old_name)
        if name_map[1] is None:
            new_name = old_name
        else:
            new_name = "_".join(name_map)
        map_tsv.append((old_name, new_name))
        if raw_records[old_name]:
            new_records[new_name] = raw_records[old_name]
    return new_records, map_tsv

def main() -> None:
    ap = argparse.ArgumentParser(description="规整 FASTA header 并生成唯一标签")
    ap.add_argument("--raw", default=str(path_and_cmd.raw_sequence_path))
    ap.add_argument("--out", default=str(path_and_cmd.renamed_sequence_path))
    args = ap.parse_args()

    print("命名和质检序列中......")

    in_path : Path = Path(args.raw)
    out_path : Path = Path(args.out)
    out_path.mkdir(parents=True, exist_ok=True)
    map_path = out_path / "map.tsv"
    seq_lens_path = out_path / "seq_lens.tsv"

    input_file_name = sorted(in_path.glob("*.fasta"))
    if not input_file_name:
        raise SystemExit(f"系统找不到文件{in_path}")
    with open(map_path, "w", encoding="utf-8") as f ,\
        open(seq_lens_path, "w", encoding="utf-8") as l:
        for files in input_file_name:
            out_file = out_path / f"{files.stem.strip()}_renamed.fasta"
            records, maps = rename_program(files, out_file)
            tem = validate_raw_seq(records, label = files.stem)
            with atomic_open(out_file, "w", encoding="utf-8") as ft:
                for strain_name, seq in records.items():
                    ft.write(f">{strain_name}\n{seq}\n")
                for old, new in maps:
                    f.write(f"{files.stem}\t{old}\t{new}\n")
                for name, seq_len in tem:
                    l.write(f"{files.stem}\t{name}\t{seq_len}\n")
                print(f"{files.stem}\tsuccessfully\t>{out_file.stem}")


if __name__ == "__main__":
    main()