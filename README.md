# Bounding errors in spatial fatigue screening of lattice wind turbine towers from compressed loads

This repository contains the analysis code and complete data for a 180 m lattice–tubular wind turbine tower. The dataset includes 342 synchronous load records, structural models and derived results. The blocked evaluation covers 336 records in 102 groups and 17 operating blocks.

## Obtain the complete dataset

Download the repository or clone it, then run these commands in its root with Python 3.12.

    python Code/download_data.py
    python Code/assemble.py ../fatigue_run

The first command retrieves the [research data](https://github.com/persistence2022/10-code-and-data/releases/tag/research-data) from this repository, checks each of the 91 ZIP parts and restores the Data directory. A source-only ZIP from the green Code button contains the programs and index. The original loads and large result files are in the linked release. Reserve approximately 21 GB for the download, extracted data and a separate working copy. For a manual download, place Data.zip.001 through Data.zip.091 together in a folder and pass its path to Code/download_data.py.

The second command checks all 4,372 indexed files and assembles a self-contained calculation directory. See the [reproduction instructions](Code/README.md) for the input columns, software, calculation stages, statistical comparisons and figure data.
