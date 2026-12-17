from pathlib import Path
import os
from contextlib import contextmanager

legal_str = set("ACGTURYSWKMBDHVNacgturyswkmbdhvn-?.*")

def read_fasta(in_path: Path) -> dict[str, str]:
    """读取目标文档，返回原始的字典记录。如dict["raw_name" : "seq"]"""
    raw_records : dict[str, str] = {}
    seq_line : list[str] = []
    raw_name = None
    with open(in_path, "r", encoding="utf-8") as f:
        for lines in f:
            line = lines.strip()
            if not line:
                continue
            if line.startswith(">"):
                if raw_name is not None:
                    raw_records[raw_name] = "".join(seq_line)
                raw_name = line[1:].strip()
                if raw_name in raw_records:
                    raise ValueError(f"{in_path}已经有{raw_name}")
                seq_line = []
            else:
                seq_line.append(line)
    if raw_name is not None:
        raw_records[raw_name] = "".join(seq_line)
    return raw_records

@contextmanager
def atomic_open(path: str | Path, mode: str = "w", **kw):
    """先写临时文件，成功后再原子替换，避免失败时留下半成品/空文件。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    try:
        with open(tmp, mode, **kw) as f:
            yield f
        os.replace(tmp, path)
    except BaseException as e:
        tmp.unlink(missing_ok=True)
        raise

def validate_raw_seq(new_records: dict[str, str], label = "") -> list[tuple[str, int]]:
    """校验原始序列是否有非法字符并返回序列长度"""
    if not new_records:
        raise ValueError(f"文件{label}里没有任何记录")
    lens  = []
    for name, seq in new_records.items():
        if not seq:
            raise ValueError(f"文件{label}里的菌株{name}不存在序列")
        len_seq = len(seq)
        bad = sorted(set(seq) - legal_str)
        if bad:
            raise ValueError(f"文件{label}里菌株{name}有非法字符{bad}")
        lens.append((name, len_seq))
    return lens