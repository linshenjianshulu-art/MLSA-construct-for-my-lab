from pathlib import Path

# 项目根目录：path_and_cmd.py 的上一级
ROOT = Path(__file__).resolve().parents[1]

raw_sequence_path = ROOT / "data" / "raw_seq"
renamed_sequence_path = ROOT / "data" / "renamed_seq"