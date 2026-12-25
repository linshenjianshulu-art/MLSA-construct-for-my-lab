import path_and_cmd, argparse
from pathlib import Path
from utils import check_species, read_fasta, atomic_open, validate_for_result


def main() -> None:
    ap = argparse.ArgumentParser(description = "串联起多个基因序列")
    ap.add_argument("--input", default = str(path_and_cmd.trimmed_sequence_path))
    ap.add_argument("--output", default = str(path_and_cmd.concatenate_sequence_path))
    ap.add_argument("--partitions", default = str(path_and_cmd.concatenate_sequence_path))
    args = ap.parse_args()

    #对进来的序列进行一个质检，确保连接之后的长度相对一致，不会出现乱套的情况
    print("正在串联多基因序列中......")
    in_path = Path(args.input)
    out_path = Path(args.output)
    partitions_path = Path(args.partitions)
    out_file = out_path / "concatenated_seq.fasta"
    partitions_file = partitions_path / "partition.txt"

    check , errors  = check_species(in_path)
    if not check:
        raise ValueError("菌株颗粒度不对齐，无法进行拼接，请检查各文件中相同菌种的菌株名称是否一致")

    #真正开始串联序列，并生成分区文件
    records : dict[str, str] = {}
    gene_tuples : list[tuple[str, int]] = []
    start_num : int = 1
    p : int = 1
    files = sorted(in_path.glob("*.fasta"))

    if not files:
        raise FileExistsError("没有找到.fasta结尾的目标文件")
    for file in files:
        tmp_record = read_fasta(file)
        le = validate_for_result(tmp_record, label = file.name)
        gene_tuples.append((file.stem, le))
        if not tmp_record:
            raise ValueError(f"[FAIL] {file} is empty")
        for name, seq in tmp_record.items():
            if name not in records:
                records[name] = seq
            else:
                tmp_str = records[name].strip()
                records[name] = tmp_str + seq.strip()
    with atomic_open(partitions_file, "w", encoding = "utf-8") as parts:
        for gene, lens in gene_tuples:
            end_num = start_num + int(lens) -1
            parts.write(f"DNA, p{p}_{gene} = {start_num}-{end_num}\n")
            start_num = end_num + 1
            p += 1
    with atomic_open(out_file, "w", encoding = "utf-8") as out:
        for name, seq in records.items():
            out.write(f">{name}\n{seq}\n")



if __name__ == "__main__":
    main()