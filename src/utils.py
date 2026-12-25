from __future__ import annotations

from pathlib import Path
import os, subprocess
from collections import Counter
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
    except BaseException:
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

def validate_for_result(records : dict[str, str | list], label = "") -> int:
    """"校验比对修建后或者串联后的序列，确保序列长度一定"""
    if not records:
        raise ValueError(f"文件{label}里没有任何记录")
    lens : list[tuple[str, int]] = []
    for name, seq in records.items():
        if not seq:
            raise ValueError(f"文件{label}里的菌株{name}不存在序列")
        fix_seq : str = ""
        if isinstance(seq, str):
            fix_seq = seq
        elif isinstance(seq, list):
            fix_seq = "".join(seq)
        bad = sorted(set(fix_seq) - legal_str)
        if bad:
            raise ValueError(f"文件{label}里菌株{name}有非法字符{bad}")
        lens.append((name, len(seq)))
    len_set = {length for _, length in lens}
    if len(len_set) != 1:
        detail = ", ".join(f"{n} : {l}" for n, l in lens)
        raise ValueError(f"文件{label}里的菌株序列不统一长度, {detail}")
    return next(iter(len_set))

def win_to_wsl(file_name):
    path = os.path.abspath(file_name)
    drive , rest = os.path.splitdrive(path)
    return "/mnt/" + drive[0].lower() + rest.replace("\\","/")

def run_wsl(args : list[str], check : bool = True ) -> subprocess.CompletedProcess:
    env = {**os.environ, "WSL_UTF-8" : "1"}
    result = subprocess.run(["wsl", *args],
                            stderr = subprocess.PIPE,
                            stdout = subprocess.PIPE,
                            text=True,
                            encoding = "utf-8",
                            errors = "replace",
                            env=env
                            )
    if check and result.returncode != 0:
        raise RuntimeError(
            f"wsl return_code:{result.returncode} when running command:{' '.join(args)}\n"
            f" stderr : {result.stderr}"
        )
    return result

def check_species(in_parent : Path) -> tuple[bool, list[tuple[str, int]]]:
    counter : Counter[str] = Counter()
    files = sorted(in_parent.glob("*.fasta"))
    base_lens = len(files)
    check = True
    errors : list[tuple[str, int]] = []
    for file in files:
        print(f"正在扫描{file}的菌株名称是否合规")
        tmp = read_fasta(file)
        counter.update(tmp.keys())
    for name in list(counter.keys()):
        if counter[name] != base_lens:
            print(f"[error] : {name} : {counter[name]} != {base_lens}")
            errors.append((name, counter[name]))
            check = False
    return check, errors