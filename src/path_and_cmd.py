from pathlib import Path

# 项目根目录：path_and_cmd.py 的上一级
ROOT = Path(__file__).resolve().parents[1]

raw_sequence_path = ROOT / "data" / "raw_seq"
renamed_sequence_path = ROOT / "data" / "renamed_seq"

mafft_sequence_path = ROOT / "work" / "mafft_seq"
trimmed_sequence_path = ROOT / "work" / "trimmed_seq"
concatenate_sequence_path = ROOT / "work" / "concatenate_seq"
iq_tree_path = ROOT / "work" / "iq_tree"
partition_path = ROOT / "work" / "concatenate_seq" / "partition.txt"

mafft_BIN = '/home/zhengzhuojun/miniconda3/envs/mafft_env/bin/mafft'
trimal_BIN = '/home/zhengzhuojun/miniconda3/envs/mafft_env/bin/trimal'
iqtree_BIN = '/home/zhengzhuojun/miniconda3/envs/mafft_env/bin/iqtree'

mafft_cmd = ["--quiet", "--auto"]
mafft_threads = 4
mafft_jobs = 4

IQTREE_MODEL = "MFP+MERGE"
IQTREE_BOOTSTRAP = 1000
IQTREE_THREADS = "AUTO"
IQTREE_SEED = 12345
IQTREE_PREFIX = iq_tree_path / "mlsa"