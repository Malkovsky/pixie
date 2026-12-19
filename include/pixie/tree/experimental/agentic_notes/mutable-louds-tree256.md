# MutableLoudsTree256 and stable node IDs

[MutableLoudsTree256](../mutable_louds_tree256.h) owns one ordered LOUDS tree
with up to 256 nodes. It combines the [leaf insertion kernels](../forest256_insert.h)
with a compile-time-selected permutation so callers can retain node IDs across
edits. `MutableLoudsTree256<Permutation>` accepts a byte-ID implementation of
[InsertOnlyPermutationBase](../../../permutations/experimental/insert_only_permutation.h)
with capacity for 256 IDs. The default is
[ArrayPermutation256<true>](../../../permutations/experimental/array_permutation256.h),
which searches the contiguous ID array using SIMD when supported. The scalar
array and both successor variants can be selected through the same template.
This note describes the insertion-only experiment, its storage costs and possible
extensions.

## Why identity needs its own index

A caller may attach data to a node and save its ID for use after edits
elsewhere in the tree. A leaf inserted at BFS position
`t` shifts each old position `i` to `i + (i >= t)`. All old nodes keep their
relative order. This reduces the identity problem to inserting one fresh
element into an ordered sequence.

The public handle is a one-byte `MutableLoudsTree256<Permutation>::NodeId`.
Only the implementation works with BFS positions.
The [TreeBase contract](../../../tree.h) allows implementation-specific numbering.

- IDs are local to one tree. Root ID is zero. `from_bfs_degrees` assigns the
  initial IDs in BFS order. Each successful insertion issues the old size.
- `number(node)` is the permanent numeric ID. `find_by_number(i)` checks the
  range before narrowing and inverts it. Both take constant time. A caller
  can index a separate array of user data by this number.
- Every parent has a smaller ID than its children, initially by BFS order and
  subsequently by creation order. This proves that the ID is a valid
  `path_key_impl`. Revisit this proof for reparenting or ID reuse.
- All existing IDs survive insertion. Recreate navigation and path views
  after success because they cache topology. Failed edits preserve the views.
  A byte alone cannot detect an ID from another tree with the same number.

## Topology and editing

The [Forest256 primitives](../../detail/forest256_simd.h) support several roots.
This owner uses one. The padded 64-byte LOUDS block encodes the root group
and one unary degree record per node in BFS order. The 512-byte
`LevelCsr256` is temporary decoded navigation data. It stores parents and
child offsets. The ID index persists across edits and serves a different
purpose.

1. Validate the parent ID, then resolve its current BFS position through
   the inverse permutation. Child ranks are zero-based. Rank equal to the
   degree appends a child.
2. Pass the current size by local copy to `insert_leaf_select0`. It locates
   delimiters using [select0_512](../../../bits.h). It adds a one to the
   parent's record and a zero for the new leaf's empty record, inserting
   the higher bit first so the lower position stays valid. The scalar scan
   provides a second way to locate the same positions.
3. On failure return `std::nullopt`. On success the kernel gives the new
   BFS position `t`. Insert the next ID there and return that ID to the user.
   The permutation owns the persistent size. Both stages have capacity 256.
   The second stage is allocation-free and cannot fail for a valid result.
   A growable version must reserve any fallible storage before editing LOUDS
   or provide rollback.

## The successor array

The design comes from “Designing the successor array” in the course
workspace's `different-thoughts/permutation_with_insertion.md`. The original
discussion uses preorder. Here the order is BFS.

- `p(i) = at(i)` maps a current position to its ID.
- `p⁻¹(id) = position_of(id)` maps an ID to its current position.
- `next[p(i)] = p(i + 1)` for every position with a successor. Following
  links reads the entries of the permutation in order. Following cycles of
  the mathematical map `i -> p(i)` would give a different traversal.

Store a single chain, partitioned into consecutive blocks. A block records
`{first, last, size}`. The directory is in traversal order. A bitmap indexed
by **ID** marks exactly the block ends. Links cross block boundaries. The
first and last directory entries identify the head and tail. The tail's link
has no meaning, leaving all 256 byte values available, including ID 255.
The element count must hold 256.

**Forward lookup.** Subtract block lengths until the offset fits. Walk that
many links from the block's first ID.

**Inverse lookup.** Follow links from the given ID to the first marked ID
`e`, counting hops `d`. Each hop increases the position by one. Scan block
records through the one ending in `e`. If their cumulative length is `s`,
the original position is `s - 1 - d`. This is why a forward chain suffices
for both directions. An ID already at a boundary takes zero hops.

**Insertion.** For `t > 0`, locate the predecessor `a = p(t - 1)`. The new
entry lives at array index `n`, wherever it falls in BFS. Copy `next[a]`
to `next[n]`, then set `next[a] = n`. At a boundary, extend the predecessor's
block and transfer its end mark to the new ID. Front insertion changes the
first block's head. The first insertion creates a singleton. The permutation
supports these cases independently of the tree, whose root stays first.

**Split.** With maximum length `B = 16`, split a 17-entry block into 8 and
9. Move the following directory records one slot, mark the new left end and
retain the old end for the right block. The link across the split already
exists. Bulk identity construction distributes IDs evenly. Every block in a
multi-block directory therefore has at least 8 entries. Immediately after
each split, one block has 9. Until the next split no length decreases.
Consequently 32 blocks would require at least 257 IDs. Initial construction
uses at most 16 blocks. A directory of 31 records is sufficient, and repeated
appends reach that bound.

**Navigation.** Decode the row at `p⁻¹(id)`. Convert parent and child positions
back through `p`. Siblings are consecutive in BFS, so a view can follow one
link for `next_sibling()` after checking the sibling boundary. To visit all
children, resolve the first once and follow links for the remaining children.
Snapshot the range before invoking a visitor because it may reset the view.

## Choosing the block size

Let `n` be the live size, `N` capacity and `m = O(1 + n/B)` the number of
blocks. The ID blocks are independent of any future topology partition.

| Directory | Both lookups and insertion, worst case | Metadata in bits for packed live records |
| --- | --- | --- |
| Flat array | `O(B + m)` | `O(m log n)` |
| Balanced tree with counts and a sparse end-ID dictionary | `O(B + log(m + 1))` | `O(m log n)` |

The array scan and the movement of directory records during a split are
both bounded by `m`. Walking links or finding a midpoint costs `O(B)`. For
a node with `d` children, enumeration adds `O(B + m + d)` work to decoding.
A tree edit adds the inverse lookup and permutation insertion to the LOUDS
kernel cost. These bounds describe the index work separately from topology.

- **Default.** Balance the two terms in `B + N/B` at `B = √N = 16`.
  The permutation accepts a compile-time block size from 2 through 254.
  The block size stays fixed as the successor permutation grows. Actual
  constants depend on sequential scans and dependent link loads.
- **Adaptive alternative.** To track `B = Θ(√n)` for a growing array, double
  `B` when `n > B²`. Rebuild the directory and bitmap in one chain walk.
  The links keep their logical values. A rebuild costs `O(n)` for that
  insertion and adds `O(1)` amortized work because thresholds grow fourfold.
- **Larger index.** A balanced block tree can locate positions by subtree
  counts. A dictionary maps marked IDs to their block records, allowing an
  upward walk to recover a prefix count. With logarithmic operations,
  `B = Θ(log n)` keeps local walks logarithmic and metadata linear in bits.
  Smaller blocks cost more metadata. Larger blocks cost more link hops.

A packed growing representation needs `n ceil(log₂ n)` bits for successors,
`n` bits for marks and `O(m log n)` bits for metadata. At `B = Θ(√n)` the
metadata is `O(√n log n)` bits. With the default block size, budget 256
bytes for links, 32 for marks, 93 for the directory and 3 for the counters.
Each of the 31 directory records contains two one-byte IDs and a one-byte
length. Compile-time checks enforce both array sizes without packing attributes.
On x86-64 with GCC 13, the successor permutation with `B = 16` occupies 384
bytes and the corresponding 64-byte aligned tree occupies 448 bytes including
LOUDS. Putting the two-byte count before the directory matters here. An extra byte of padding can push the
owner over a cache-line boundary.

Global IDs in a larger tree will need wider storage even if each forest
still fits in 256 nodes. Repacking on width changes needs its own cost model.

## Verification and future work

The shared permutation suite is in
[insert_only_permutation256_tests.cpp](../../../../../src/tests/insert_only_permutation256_tests.cpp)
under `permutation_tests`. For tree integration, use
[forest256_insert_tests.cpp](../../../../../src/tests/forest256_insert_tests.cpp)
in `tree_tests`. The permutation suite compares both directions against a vector
after each insertion. The typed tree suite exercises all four scalar/SIMD
permutation configurations and compares stable IDs and ordered children
against `ReferenceForest`, whose vector indices are creation IDs. Exercise saved
parents after shifts, boundary splits, ID 255 with a successor, failed edits,
view reset during enumeration and paths across sibling groups.

The mentor suggested starting with local operations and SIMD on small LOUDS
forests, then exploring a B-tree-like hierarchy. Its leaves would hold bounded
forests and its internal nodes would store local routing information.
How to split a forest and preserve cross-forest links remains open.
Concatenating local BFS orders
does not in general produce global BFS order. Decide which order the global
ID index tracks before applying a local insertion position to it. Deletion
also needs an explicit policy for stale IDs, reuse and dense numbering.
