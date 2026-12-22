"""Input and output folders for the Supplementary Data builders (override with environment variables)."""
import os
SUPP_INPUT = os.path.abspath(os.environ.get("SUPP_INPUT", "supp_tables_input"))  # made by collect_supp_tables.sh
TREE_INPUT = os.path.abspath(os.environ.get("TREE_INPUT", "tree_inputs"))        # made by collect_trees.sh
BUILD = os.path.abspath(os.environ.get("BUILD", "build"))                        # working files and the .xlsx output
os.makedirs(os.path.join(BUILD, "xlsx"), exist_ok=True)
