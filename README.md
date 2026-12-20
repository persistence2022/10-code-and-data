# Bounding errors in spatial fatigue screening of lattice wind turbine towers from compressed loads

The archive contains 342 synchronous load records for a 180 m lattice–tubular wind turbine tower, structural models, analysis programs and numerical results. A blocked evaluation uses 336 records in 102 groups across 17 operating conditions.

## Retrieve the complete data

Download the current repository or clone the main branch. Run the following commands with Python 3.12 from its root.

    python Code/download_data.py
    python Code/assemble.py ../fatigue_run

The repository contains the programs, file index, plotting inputs, cost analyses and the 56-record receiver study. The first command downloads the 91 parts of the [original histories and numerical archive](https://github.com/persistence2022/10-code-and-data/releases/tag/research-data), restores the other files under Data and checks all digests. Keep the files from the main branch together with the extracted data. To reuse previously downloaded parts, pass their folder as an argument to Code/download_data.py.

The second command verifies all 4,386 indexed files and creates an independent working tree. Allow about 21 GB of free space. The [reproduction guide](Code/README.md) lists software, input conventions and commands for each analysis.

## Interpretation of the numerical tables

- Data/assessment/location_costs.csv compares direct location testing with a sufficient field-only condition for cubic demand.
- Data/assessment/dual_tolerance_totals.csv and dual_tolerance_intervals.csv compare four summaries under simultaneous cubic and fifth-power requirements.
- Data/query_blocks contains the 56 records used for changed load directions and angular grids. Each type of change gives 224 evaluations across two settings and two exponents. Data/query contains the three representative examples and the 336-record transmission comparison.
