# Decision forest experiments

Batch size determines which dimension to parallelize. For one row, parallelize across trees. For a large batch, parallelize across samples. Both approaches use exact feature bins to avoid repeating floating-point comparisons.

- **Short batches:** Number leaves in left-to-right DFS order. For each feature bin, precompute a mask that rules out the left subtree of every split taking the right branch. OR the masks and take the first surviving leaf. Reconstructing the masks from individual split intervals saved space but lost the benefit of combining splits ahead of time.
- **Large batches:** Walk split instructions in postorder. Each instruction selects between its children's results for many samples at once. Trees with more than 31 splits are partitioned into connected tiles. The partition favors fewer visited tiles under uniform leaf weights. Samples that select the same continuation share an active mask.
- **Other layouts:** Fixed-height tiles compared several levels at once but wasted lanes on irregular trees. Shape-specific masks reduced padding. Interleaving trees hid some dependent loads. Regrouping samples worked best when rows followed similar paths, and moving rows or transposing inputs could erase the gain.
- **Categorical splits:** Reordering category IDs to fit short inline bitmaps sometimes required many versions of one feature. Precomputing membership answers avoided that search. The packed evaluator uses shared bitmap tables and can remap sparse IDs before lookup.

## Ideas tested separately

Sharing DFS-ordered leaf values between the two evaluators saved memory with little timing change on single-tile trees. Compressing path tables with a default byte per position and storing only exceptions saved more space but usually slowed warm lookups. Direct descent for a lone sample entering a continuation tile avoided a full SIMD evaluation. Switching at three samples helped balanced trees but could be much slower on long, narrow trees.

The earlier implementations and their controls are together at `a51ce90` in `include/pixie/decision_tree/` and `src/benchmarks/decision_tree.cpp`. The separate prototypes above are not in that revision. When comparing results, distinguish leaf lookup from full prediction including input preparation and accumulation. The 31-leaf LightGBM Airline model and the larger Treebeard Airline model are different fixtures.
