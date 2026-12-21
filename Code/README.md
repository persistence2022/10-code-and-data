# Spatial fatigue in lattice wind turbine towers

The two directories Code and Data form one research package. The [repository](https://github.com/persistence2022/10-code-and-data) provides the code and a link to the complete [data archive](https://github.com/persistence2022/10-code-and-data/releases/tag/research-data).

## Prepare a working copy

Keep Code and Data in the same parent directory. Run these commands from that parent with Python 3.12. The working copy needs the actual matrices. For example, DLC12(2).mat and DLC64(2).mat contain 388184604 and 127857113 bytes. Use a short local path and a new destination outside the package.

    python Code/assemble.py --check
    python Code/assemble.py ../fatigue_run
    cd ../fatigue_run
    python -m pip install -r requirements.txt

The first command verifies the files listed in Data/checksums.csv. The second copies them into a separate working tree, combines the matching relative directories and checks every output digest. The commands below assume that working tree as the current directory. Analyses may replace their own generated tables there.

## Read the load histories

Each record starts with time in seconds followed by nine stations in ascending elevation. In each station the supplied columns are Mx, My, Mz, Fx, Fy, Fz. The recovery matrix uses Fx, Fy, Fz, Mx, My, Mz. At 87.5 m, use columns 53–55 followed by columns 50–52 with one-based indexing. For each channel subtract the record mean. Keep the original 0.05 s spacing, endpoints and half cycles. Never join different records before counting. The occurrence manifest supplies the original seed, local identifier and weight for each file. The source names 1.2d0v12_s5, 2.4Ad0v14_s704 and 6.4d0v22_s10 correspond to DLC12d0v12s1, DLC24Ad0v14s1 and DLC64d0v22s1.

## Check the archived results

The inputs comprise 342 synchronized 55-column load histories. The evaluation uses 336 records, 102 associated groups and 17 condition blocks. Six start and stop records enter the aggregate separately. The two recovery maps use 6 or 54 input components. The point grid has 224 members, two ends and 12 angles. Units are s, N, N m and MPa. The recovery operators stored in Pa are divided by one million once.

    python Postprocessing.py
    python rank_transfer.py project ../rank_tables
    python assessment/check_ranks.py
    python assessment/check_fields.py
    python assessment/check_aggregate_bounds.py
    python assessment/check_decisions.py

The rank checks use equal total weight per group and preserve the pairing of all methods. The field check verifies the stored full-response arrays, recomputes three single-interface examples and omits one complete condition block at a time from the occurrence–duration aggregate. The six diagnostic records remain in each omission. The aggregate bound calculation assumes full information for these six records. The decision comparison uses interval endpoints available to the receiver and reserves the reference fields for scoring.

## Verify the inputs and recompute representative records

Start MATLAB R2024b with -singleCompThread and the Signal Processing Toolbox. The verification checks the supplied file digests, units, dimensions and partitions. The representative calculation reads one complete history per operating family, recomputes both recovery fields and tests serialization and receiver bounds. Use a new directory for each output.

    projectRoot = fullfile(pwd,'project');
    addpath(fullfile(projectRoot,'code'));
    run_reproduction('verify',fullfile(pwd,'verification'),projectRoot);
    run_reproduction('smoke',fullfile(pwd,'representative'),projectRoot);

Verify the new outputs from Python.

    python project/reproduction/computation/verify_fresh_results.py representative

## Mechanical comparisons and receiver queries

Run the following in MATLAB from the same working directory. The comparisons use the archived Abaqus B33 end-force exports and MATLAB model matrices. The stress-transfer checks hold the input histories fixed and include all records with local seed index 1 in the 17 condition blocks.

    addpath(fullfile(pwd,'mechanics'),fullfile(pwd,'query'));
    check_mechanics(pwd);
    check_joint(pwd);
    run_receiver_queries(fullfile(pwd,'project'),fullfile(pwd,'query'));
    run_hybrid_queries(fullfile(pwd,'project'),fullfile(pwd,'query'));

The default mechanical calculations call MATLAB rainflow. On Windows, SpatialCycles.cs supplies an optional independent stack implementation. Compile it as SpatialCycles.dll in mechanics with a .NET Framework C# compiler and use check_mechanics(pwd,false,true) and check_joint(pwd,true) to repeat the accelerated counts. MidpointCheck compares the resulting fields with the stored MATLAB reference. The query directory contains the three representative records used to illustrate the angular and orientation comparisons. The 56-record results in Table S26 come from the block comparisons below. For the angular queries, MATLAB interpft interpolates periodic demands or the residual relative to the five-history field separately at each end. Add the residual to the new five-history field before clipping the sum to zero from below. Preserve the initial values at the original angles. Summarize both sets of queries with the following command.

    python query/summarize_queries.py project query

## Reevaluate directions and angular grids for 56 records

After assembly, run the following in MATLAB from the working directory. This calculation reads the original 54-channel histories and recomputes the full reference, Axis prediction and bounds, and five-history estimates for all 56 records. It retains the response-POD basis of each held-out fold and the original cubic Axis rank.

    addpath(fullfile(pwd,'query_blocks'));
    run_block_queries(pwd,fullfile(pwd,'query_blocks'));

The default uses MATLAB rainflow. To reproduce the accelerated counts on Windows, compile mechanics/SpatialCycles.cs in the working directory with the .NET Framework compiler. In PowerShell use the following command.

    & "$env:WINDIR\Microsoft.NET\Framework64\v4.0.30319\csc.exe" /nologo /t:library /optimize+ /out:mechanics\SpatialCycles.dll mechanics\SpatialCycles.cs

Then use the accelerated option in MATLAB. Arguments 3 and 4 specify the one-based subset index and number of subsets. The values 1 and 1 cover every record.

    run_block_queries(pwd,fullfile(pwd,'query_blocks'),1,1,true);

Summarize either run in Python.

    python query_blocks/summarize_blocks.py

The Axis and hybrid tables each have 560 rows. These include 112 original-grid evaluations and 224 for each change of query. The two exponents and two settings are repeated calculations for each record. The nested comparison gives discrepancies at the original nodes. The outcomes table separates observed errors from bounds, and resolution_effects.csv separates angles and exponents. An observed maximum uses a relative deficit no greater than 1e-10.

## Spatial screening and precomputed directions

Run the following command from the assembled working directory after the query tables are available.

    python assessment/spatial_decisions.py

For scenario A, this calculation weights each record by its occurrence count and duration. It uses the cubic selection for each packet and evaluates fifth-power demand at all 5,376 points. The six start-up and shutdown records contribute their complete fields. In assessment/exposure_points.csv, reference identifies points at or above 95% of the peak. The guaranteed and possible columns give membership under the aggregate intervals. The bound columns give the largest deficit allowed at that point in percent. The file exposure_member_peaks.csv lists the reference maximum on each member with a point within 5% of the peak (Table 4).

The query_records.csv table counts passes for each record over two settings and two exponents, separately for rotation and refinement. The record totals in query_record_totals.csv require all four comparisons to pass. Grid tests combine the field and location criteria. The continuous test applies to the location deficit alone.

## Choosing a point, a member end or a member

Run the following command in the assembled directory with the archived multistation response-POD fields and assessment/dual_tolerance_totals.csv.

    python assessment/location_scales.py

The following tables use the 12-angle grid. A location passes when its maximum sampled demand reaches at least 95% of the global sampled maximum for every field in the interval box. The selected point maximizes the prediction. Its end contains 12 points and its member contains 24. Each index starts at 1.

- assessment/location_scales.csv gives the fifth-power tests for all four packets at their own cubic ranks for each of 336 records. A fixed point passes for every field at the same angle. An end can pass with a different qualifying angle in each field. The lower and rival_upper values are in MPa to the fifth power per second. The fixed columns refer to the cubic rank selected by Axis + 16. The field_pass column tests the 5% field bound at the packet’s own cubic rank. Observed losses compare the maximum full-history demand in the indicated set with the full-history peak.
- assessment/packet_comparison.csv counts groups passing both fifth-power bounds at fixed cubic Axis ranks and at each packet's own cubic ranks. Byte totals include the allocated basis costs across 336 records. The dual ranks meet both 5% bounds for both exponents. The anchored rank columns use the Axis + 16 ranks throughout. The last six columns count individual records at each packet's own cubic ranks.
- assessment/packet_exposure.csv gives scenario A fifth-power results for each packet at its own cubic ranks and for each block omission. The six exact histories remain in every sum. A blank set contains no points. The continuous candidate lists retain a member if its largest sampled upper endpoint times the angular factor in Eq. (13) reaches 95% of the largest sampled lower endpoint on the tower. The full column uses the exact sampled field as both endpoints. These lists are conservative. The continuous bounds refer to the four sampled points in Table 4.
- assessment/anchor_coverage.csv lists the training-selected anchors in order. Each share is the percentage of the total exposure-weighted fifth-power demand at the stated point contributed by that block, including the six exact records in the denominator.
- assessment/subset_boxes.csv gives the sizes of the finite enumeration in Section S4. The program compares the two subset tests with all corner fields of each box.

## Stability of the assessment locations and coverage of three orientations

Run the following command from the assembled directory after the selected fields, rotation tests and planned field sizes are available.

    python assessment/screening_sensitivity.py

The calculation uses the archived multistation response-POD fields. In assessment/exposure_omissions.csv the first row includes all 342 records. Each remaining row drops one evaluation block, keeps the six exact histories and holds the fitted bases, J+ cubic ranks and relative occurrence-duration weights fixed. The fifth-power aggregate uses the 12-angle grid. Summing unnormalized weights gives the same sets and relative deficits because the common scale cancels. Point and member identifiers start at 1. Each member has 24 points. A blank guaranteed_points cell denotes an empty set. The bound and loss columns report the interval bound and the full-history deficit at the indicated point, in percent.

In assessment/direction_coverage.csv the original, rot22_5 and rot45 columns indicate whether the original cubic Axis packet meets both 5% grid bounds for both exponents at that orientation. The both_rotations column requires the last two tests and all_three requires all three. The extra_pairs column counts one additional pair of complete fields for each orientation failing any bound. The calculation uses the record-specific sizes in query_blocks/planned_direction_costs.csv and assumes the sender retains the histories. The axis_plus_fields_bytes column includes the original basis share and any such extra fields. The planned_bytes column covers all three pairs sent directly. Both totals exclude control messages, network overhead and execution time.

For the planned orientations in Section S21, run the following commands in MATLAB from the assembled working directory.

    addpath(fullfile(pwd,'query_blocks'));
    measure_planned_fields(pwd,fullfile(pwd,'query_blocks'));

Pass true as a third argument to use the compiled SpatialCycles.dll described above. The calculation stores the complete two-exponent fields in a separate uncompressed MAT file with metadata for each direction. The agreed order is 0°, 22.5° and 45°. The file query_blocks/planned_direction_costs.csv reports the serialized byte counts and the cost of a single Axis packet for each record, including the original within-block basis allocation. The comparison excludes computation and transfer time.

## Repeat the grouped analysis

Use a separate destination that does not yet exist. A full run requires additional storage and computing time. Parallel Computing Toolbox supports process workers. Regenerating the commercial solver outputs also requires Abaqus.

    python project/code/prepare_isolated_analysis.py --source project --destination ../fatigue_analysis

From the assembled working directory in MATLAB, use the following commands.

    addpath(fullfile(pwd,'project','code'));
    analysisRoot = fullfile(fileparts(pwd),'fatigue_analysis');
    run_analysis('audit',analysisRoot);
    run_analysis('all',analysisRoot,'ISOLATED_REPRODUCTION_COPY');

The analysis settings are in project/analysis/config/analysis_config.json. Raw histories and structural inputs are in project/inputs. The grouping file is project/partition/planned_validation_folds.csv. The table project/analysis/mechanics/archive_aggregation/aggregation_manifest.csv maps source identifiers, original seeds, durations and occurrence weights. project/extensions contains the exact spatial sets, matched-rank decomposition, byte comparisons and source-reuse experiments. The paired block bootstrap varies the composition of the observed archive. Computation times, serialized file metadata and compressed sizes can vary across machines. The distribution checksums cover the supplied files.

## Paired cost of satisfying both exponents

Run the following command after assembly from the working tree.

    python assessment/dual_costs.py

The program reads the held-out rank grids in project/analysis/results/evaluation. It selects the first compressed rank meeting both bounds for each exponent and the first meeting all four bounds simultaneously. It uses the measured sizes for packets that store both exponents, with one share of the fold basis per record. The six output tables are written beside the script. To write to a different directory, supply the working tree and output directory as positional arguments in that order.

    python assessment/dual_costs.py . ../paired_results

- dual_selections.csv lists each record, interface, first acceptable ranks, measured costs and changes from pass to fail as rank increases.
- dual_rank_profiles.csv counts increases in each scalar bound exceeding 1e-10 between adjacent candidate ranks. A reversal refers to loss of joint acceptance at the next rank.
- dual_paired_costs.csv pairs Joint8 with 16 anchors (J+) and Axis for each record. It first substitutes J+ at the Axis rank and then changes to the selected J+ rank.
- dual_strata.csv reports costs by family, wind-speed block and full evaluation set. Total costs sum bytes over records. The mean change in percentage points assigns equal weight to groups and then to records within each group.
- dual_block_omissions.csv recomputes the statistics after removing one operating block at a time.
- dual_paired_effects.csv gives estimates, 2.5th and 97.5th bootstrap percentiles and the range across all 17 omissions.

All changes subtract Axis from J+. Packet ratios use the corresponding full packet for each record. The change in total bytes as a percentage uses the Axis total as denominator. Quantiles select the first value whose cumulative weight reaches the stated probability. The change in medians and the median of paired differences are distinct statistics. The bootstrap uses 10,000 paired draws from 9 normal, 5 fault and 3 parked blocks with replacement within each family. Fitted models are held fixed. Blocks are sorted by family and numerical wind speed. The random generator is NumPy default_rng with seed 2701. Percentile endpoints use linear interpolation.

## Evaluate the cost of locating a peak

Run these commands in the assembled working directory.

    python assessment/location_costs.py
    python assessment/dual_tolerance.py

For cubic demand with multistation response-POD and Axis, location_ranks.csv and location_costs.csv compare three stopping rules on the same ascending rank grid. The field-only limits are 5% and 2.5%. The direct rule tests field and location bounds at 5% each. The saving relative to the sufficient 2.5% field rule uses that rule's total bytes as denominator.

For both exponents, dual_tolerance_selections.csv gives the first common rank meeting all four bounds. The totals compare each summary with Axis under the same tolerance, at 1%, 2%, 5% and 10%. Family and nonparked subsets retain the fitted bases, anchors and allocated bytes. The intervals are marginal paired percentiles using the same 10,000 stratified draws for every tolerance. The record-level comparisons share the inputs in the preceding section.

## Reconstruct the data directory

A local package containing Code and the complete Data directory needs no download. A checkout of the GitHub repository includes the programs, plotting inputs, analysis tables for selection costs and changed queries, and the file index. For the complete data, run the command below from the repository root using Python 3.12 with a short path and about 15 GB of free space. An optional argument specifies a cache outside the working tree. The script resumes from verified parts, combines all 91 parts, extracts the original files and checks the file index. It preserves files already present.

    python Code/download_data.py

Alternatively, save all Data.zip.001 through Data.zip.091 files from the research-data release to one folder, then supply that folder as the cache argument. Extracting the first part with 7-Zip also restores the Data subtree. Keep all files supplied in the repository, including the index and small tables under Data, when unpacking the archive. The Code and Data trees together contain the inputs for all calculations.

## Locate the plotted values

For Figure 1(a), Data/figure_inputs/section_moment_excerpt_121points.csv contains every fifth value from the first 601 samples in columns 2, 26 and 50 of the normal-operation record 1.2d0v12_s5. Each excerpt is centered and divided by its maximum absolute deviation. The retained histories and intervals in the workflow illustrate the processing steps.

Use project/extensions/exact_sets/results/F08_spatial_certificates_data_members.csv and the corresponding points table for Figure 6 and the graphical abstract after assembly. The tables in project/analysis/figures_formal/results/evaluation with the same names apply the conservative global threshold. Figure 7 uses the paired block bootstrap intervals. Figure S9(e) takes the numerical root margins for response_POD with joint8_anchor16 at exponent three from test_metrics.csv. The three other tables in Data/figure_inputs supply cycle counts, ideal screening speedup and paired encoder timings for Figure S10.
