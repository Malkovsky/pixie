# Decision forest experiments

Batch size determines which dimension to parallelize. For one row, parallelize across trees. For a large batch, parallelize across samples. Both approaches use exact feature bins to avoid repeating floating-point comparisons.

- **Short batches:** Number leaves in left-to-right DFS order. For each feature bin, precompute a mask that rules out the left subtree of every split taking the right branch. OR the masks and take the first surviving leaf. Reconstructing the masks from individual split intervals saved space but lost the benefit of combining splits ahead of time.
- **Large batches:** Walk split instructions in postorder. Each instruction selects between its children's results for many samples at once. Trees with more than 31 splits are partitioned into connected tiles. The partition favors fewer visited tiles under uniform leaf weights. Samples that select the same continuation share an active mask.
- **Other layouts:** Fixed-height tiles compared several levels at once but wasted lanes on irregular trees. Shape-specific masks reduced padding. Interleaving trees hid some dependent loads. Regrouping samples worked best when rows followed similar paths, and moving rows or transposing inputs could erase the gain.
- **Categorical splits:** Reordering category IDs to fit short inline bitmaps sometimes required many versions of one feature. Precomputing membership answers avoided that search. The packed evaluator uses shared bitmap tables and can remap sparse IDs before lookup.

## Short batches on large numerical trees

Path masks support at most 32 leaves per tree. When a tree needs continuation tiles, `Optimization::Balanced` can instead advance eight independent trees per row. Each step selects a child by comparing the row's exact feature rank with a cut index. Two rank slots per feature let missing values go left or right without a branch at each split. The evaluator adds the selected payloads in tree order.

The index shares cut dictionaries and leaf values with the packed evaluator. It adds eight bytes per split and is rebuilt on load. `Optimization::Throughput` skips it. The packed evaluator handles forests with fewer than eight trees, categorical columns, more than 65,535 cuts in a column, more than 1,024 tiles in a tree or an index over 16 MiB per output channel.

The initial direct traversal experiment compared one, four and ten trees in flight on the 100-tree XGBoost Airline and HIGGS classifiers. Direct descent alone accounted for most of the improvement. Ten-way interleaving reduced single-row latency another 14-17% over sequential descent. The prototype beat packed scoring at eight rows but lost at 16 on both models. This motivated a conservative eight-row cutoff, not an optimality claim for the rank-based implementation.

With the rank index, single-row prediction fell from 6.8 to 1.9 microseconds on Airline and from 8.3 to 2.7 on HIGGS. Owned storage rose by 44% and 39%, respectively. These are medians from separate runs on a Ryzen 7 8845HS, GCC 13.3 `-O3 -march=native`, one pinned thread, nine shuffled warm rounds. Each pass scored 2,000 sampled rows plus the first 48 again. We checked raw margins against XGBoost 3.0.4 within `1e-5`. Loading and compilation were outside the timed loop.

Input order matters. On a 100-tree, 255-leaf-per-tree LightGBM regressor trained on the 28-feature binary example, rotating through 500 rows took 3.71 microseconds per single-row call versus 4.56 for lleaves 1.3.0. Repeating one row took 1.76 versus 0.38. The native comparison includes input conversion from float32 and excludes model compilation. Neither pattern alone describes serving latency.

## Ideas tested separately

Sharing DFS-ordered leaf values between the two evaluators saved memory with little timing change on single-tile trees. Compressing path tables with a default byte per position and storing only exceptions saved more space but usually slowed warm lookups. Direct descent for a lone sample entering a continuation tile avoided a full SIMD evaluation. Switching at three samples helped balanced trees but could be much slower on long, narrow trees.

The earlier implementations and their controls are together at `a51ce90` in `include/pixie/decision_tree/` and `src/benchmarks/decision_tree.cpp`. The separate prototypes above are not in that revision. When comparing results, distinguish leaf lookup from full prediction including input preparation and accumulation. The 31-leaf LightGBM Airline model and the larger Treebeard Airline model are different fixtures.

## Sparse continuation groups (discarded)

Keep the batched scorer bottom-up even when only one sample reaches a tile. The experimental alternative queued up to four samples from different tiles of the same tree and advanced their paths independently. It switched only for groups of at most four samples with at most eight decisions left on the longest path. This is separate from interleaving trees for a short input batch.

The first prototype reduced median scoring time by 11-16% on AVX-512 and 14-23% on AVX2 for the Airline and HIGGS tree structures with integer test payloads (Ryzen 7 8845HS, GCC 13.3, one pinned thread, 2,000 rows). Occupancy alone was unreliable: switching on a sparse 31-decision chain nearly doubled AVX-512 time. A tile with no further continuations can still have a long path.

In a separate AVX-512 profile of 100 synthetic numerical trees, bottom-up calls with one to four active samples accounted for about 10% of total scoring time at depth eight and 60% at depth ten. That time is not all recoverable. On the random depth-ten workload the first prototype reduced scoring time from 3.36 to 2.09 microseconds per row, but a reconstruction increased it from 3.52 to 4.17. Both matched baseline predictions. The inconsistent gains did not justify subtree depth metadata, queue management and a second traversal path inside the batch kernel.

## Exact threshold search for symmetric forests

The hybrid prototype starts with four-way SIMD search. Each sample compares against three pivots in parallel to resolve two binary decisions per step. Pure K-way search shortens the dependency chain but needs multiple pivots per lane even after lanes diverge. Switching to binary search deeper down reduces that to one pivot per lane per step. The work depends on cut count, not cut spacing.

On Zen 4 (GCC 13, `-march=native`), the hybrid reduced median full prediction time per sample versus public `predict` by 9-16% for f32 and 35-37% for f32 inputs and cuts widened to f64. Optimized binary search alone was similar for f32 and slightly slower for f64. We timed 11 shuffled warm rounds of 448 samples on 256-tree symmetric CatBoost models at depths 5, 6 and 8, trained on LightGBM's 28-feature binary example data.

- Plain radix lookup narrows the search cheaply unless cuts cluster in one bucket. A succinct unary directory shrank from 256 to 80 bytes per feature but added select operations. Interpolation avoided the directory but needed costly corrections under skew.
- Half-precision prefixes were slightly faster on the trained models. Doubles near 1 spaced `2^-43` apart shared a prefix and forced long full-precision scans (Clang: 689 ns per sample versus 163 ns for the hybrid).
- A `PEXT` sketch distinguished stored separators but could misroute queries that differed in omitted bits. With 254 random synthetic cuts, 18-23% of uncorrected lookups chose the wrong block. Exact routing required full-key correction.
- Predicate masks allowed trees to reuse split outcomes directly, but storing a bit per sample per cut and assembling leaf indices cost more space and work than reusing one byte per sample per feature on cut-heavy columns.
