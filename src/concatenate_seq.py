import path_and_cmd
from utils import check_species

in_path = path_and_cmd.trimmed_sequence_path
check : bool = check_species(in_path)
if not check:
    raise ValueError("请检查菌株物种是否一致")
