# Bounding errors in spatial fatigue screening of lattice wind turbine towers from compressed loads

The archive contains 342 synchronous load records for a 180 m lattice–tubular wind turbine tower, structural models, analysis programs and numerical results. A blocked evaluation uses 336 records in 102 groups across 17 operating conditions.

## Retrieve the complete data

Download the current repository or clone the main branch. Run the following commands with Python 3.12 from its root.

    python Code/download_data.py
    python Code/assemble.py ../fatigue_run

The repository contains the programs, file index, plotting inputs, cost comparisons and the 56-record receiver study. The first command downloads the 91 parts of the [original histories and numerical archive](https://github.com/persistence2022/10-code-and-data/releases/tag/research-data), restores the other files under Data and checks all digests. Keep the files from the main branch together with the extracted data. To reuse previously downloaded parts, pass their folder as an argument to Code/download_data.py.

The second command verifies all 4,402 indexed files and creates an independent working tree. Allow about 21 GB of free space. The [reproduction guide](Code/README.md) lists software, input conventions and commands for each analysis.

## Interpretation of the numerical tables

- Data/assessment/packet_comparison.csv and location_scales.csv compare four summaries at cubic ranks. With J+, the selected point meets the fifth-power location guarantee in 258 of 336 records and the selected end in 296. Requiring the field bound as well gives 149 and 158 records, respectively.
- Data/assessment/packet_exposure.csv and anchor_coverage.csv relate the two priority locations to the training-selected anchors. Both anchored packets identify the same two guaranteed points under the supplied weights. The continuous candidate lists use a separate angular bound. See Code/assessment/location_scales.py and Sections S4 and S19.
- Data/assessment/exposure_member_peaks.csv gives the four members within 5% of the exposure-weighted fifth-power peak in the full histories (Table 4). At the cubic ranks, the J+ intervals guarantee near-peak points on members 7 and 42. Data/assessment/exposure_points.csv gives all 5,376 points and the two membership tests.
- Data/assessment/exposure_omissions.csv reports the J+ near-peak sets after each of 17 block omissions. The four candidate members persist throughout, and both priority points retain their guarantee in 14 cases.
- Data/assessment/direction_coverage.csv requires both grid bounds at both exponents for each orientation. The original Axis packet passes at all three orientations for 32 of 56 records. Supplying complete pairs for 38 record-orientation combinations adds 3,367,296 bytes, bringing the payload to 37,554,824 bytes. See Code/assessment/screening_sensitivity.py and Sections S19 and S21.
- Data/assessment/query_record_totals.csv requires a record to pass at both settings and both exponents. The original Axis packets meet both grid bounds in all four comparisons for 41 of 56 records after rotation and 15 after grid refinement.
- Data/query_blocks/planned_direction_costs.csv compares measured bytes for three precomputed pairs of demand fields and one reusable Axis packet per record. See Section S21 for the distinction between directions specified before and after transmission.
- Data/assessment/location_costs.csv compares direct location testing with a sufficient field-only condition for cubic demand.
- Data/assessment/dual_tolerance_totals.csv and dual_tolerance_intervals.csv compare four summaries under simultaneous cubic and fifth-power requirements.
- Data/query_blocks contains the 56 records used for changed load directions and angular grids. Each type of change gives 224 evaluations across two settings and two exponents. Data/query contains the three representative examples and the 336-record transmission comparison.
