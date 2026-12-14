# Parallel Store Rebuild Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run the serial O(N) passes of the resort and store rebuild with Kokkos host threads. These passes are the column permutation, the rebuild plan, the local resort classification, the particle index and `set_index_map`. Results must stay bitwise identical for every thread count.

**Architecture:** Each pass becomes a `Kokkos::parallel_for` / `parallel_reduce` / `parallel_scan` over rows or cells on `Kokkos::DefaultHostExecutionSpace`. Every write goes to a slot that is a pure function of the row or cell index, so the result cannot depend on the thread count. Order-dependent steps (staging moved particles, resolving duplicate ghost ids) either stay serial over the small subset they touch, or use an order-independent rule such as the minimum row.

**Tech Stack:** C++20, Kokkos (OpenMP host backend), Boost.Test, ESPResSo Python testsuite.

**Spec:** Measurements in `.claude/reviews/bench-eliminate-particle.md` (ant, 2026-12-14). Store design in `docs/superpowers/specs/2026-07-03-array-based-particle-storage-design.md`.

## Global Constraints

- Results are bitwise identical to the serial code at every thread count: same row order, same cell ranges, same index map, same pack order.
- Use `Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>`, as in `src/core/forces.cpp:252`. Use no raw OpenMP pragmas and no `omp_get_thread_num()`.
- Ragged and POD sidecars are `std::vector`. Parallel code may only assign distinct, pre-sized elements, never `push_back` or `resize`.
- Build: `/ssd/weeber/eliminate_Particle_builds/build-maxset` (`make -j8 && make -j8 unit_tests_executables`) and `build-assert` (RelWithAssert). Commit with `/usr/bin/pre-commit run --files ...` and then `git commit --no-verify`. Run `maintainer/format` on changed files. Comments describe the current state only.
- Do not benchmark on the local machine (shared). Performance is measured on ant at the end (Task 6).

## Review Focus

1. **Empty and tiny stores:** zero local rows, zero ghosts, a single cell. Parallel ranges of length 0 must be no-ops. Covered by Task 1 and Task 2 tests.
2. **Pending-removed rows during resort classification:** they must be skipped exactly as now, never migrated. Covered by the Task 3 test.
3. **Duplicate ghost ids** (periodic images of one particle on a small box): the index must resolve to the same row as the serial "first ghost wins" rule, and a local particle must win over any ghost. Covered by the Task 4 test.
4. **Thread count of 1 vs many:** identical trajectories. Covered by Task 5.
5. **Rows without a source** (`permutation[r] < 0`): they must be seeded with defaults, including the ragged sidecars, which must come out empty. Covered by the Task 1 test.

---

### Task 1: Parallel column permutation and default seeding

**Files:**
- Modify: `src/core/particle_store/ParticleStore.cpp:37-98` (`permute_column`, `permute_column_scalar`, `permute_sidecar`, `permute_ragged_sidecar`) and `:310-430` (`permute_rebuild`, the seeding loop)
- Test: `src/core/unit_tests/ParticleStore_test.cpp`

**Interfaces:**
- Produces: unchanged signatures. `ParticleStore::permute_rebuild(std::span<int const>, std::size_t n_local, std::size_t n_ghost)` now runs threaded.

- [ ] **Step 1: Write the test** `permute_rebuild_large_random_matches_reference`. Fill a store of 5000 rows with `fill_maximal` (from `ParticleStoreMaximalPopulation.hpp`). Build a random permutation in which about 10 % of the entries are `-1`, with a fixed seed. Compute the expected rows with a serial reference loop in the test (copy of each source row via `copy_row` into a second store; `seed_default_row` for `-1`). Run `permute_rebuild` and `check_row_equal` every row against the reference.
- [ ] **Step 2: Run it.** `ctest -R ParticleStore_test` must pass against the serial code. The test guards the refactor; it is not expected to fail first.
- [ ] **Step 3: Make the four helpers threaded.** Each helper becomes one `Kokkos::parallel_for` over `new_row` in `[0, permutation.size())` with the same body. The ragged helper keeps `std::move` of the element.
- [ ] **Step 4: Make the seeding loop threaded.** The loop at the end of `permute_rebuild` (`seed_default_row` for `permutation[r] < 0`) becomes a `parallel_for`. First check that `seed_default_row` writes only row `r` of every column and sidecar and does not resize anything; if it resizes, split the resize out before the loop.
- [ ] **Step 5: Run the tests.** Run `ctest -R "ParticleStore_test|MigrationPack_test"` in both builds, and run the test once with `OMP_NUM_THREADS=8`. All must pass.
- [ ] **Step 6: Commit** with the message "Permute store columns with Kokkos threads".

### Task 2: Parallel rebuild plan

**Files:**
- Modify: `src/core/cell_system/CellStructure.cpp:500-523` (`plan_store_rebuild`) and `:584-615` (range write-back in `ensure_particle_store_synchronized`)
- Test: `src/core/unit_tests/EspressoSystemStandAlone_test.cpp` (existing resort and rebuild cases) plus the new test below

**Interfaces:**
- Consumes: `for_each_store_cell`, `Cell::rows()`, `Cell::staged()`, `count_live_rows()`.
- Produces: the `StoreRebuildPlan` fields (`permutation`, `staged_copies`, `cell_ranges`, `number_of_local_rows`), unchanged in type and order.

- [ ] **Step 1: Write the test** `plan_store_rebuild_order` (unit test in `EspressoSystemStandAlone_test.cpp`, single rank). Add particles to several cells, mark two for removal, stage two moves, then call `ensure_particle_store_synchronized()`. Assert the resulting cell ranges and the row → id sequence against the expected order: per cell, the surviving rows in old order and then the staged rows; local cells before ghost cells.
- [ ] **Step 2: Run it against the serial code.** It must pass.
- [ ] **Step 3: Restructure `plan_store_rebuild`** into three passes:
  1. a parallel loop over cells that computes `live_count + staged_count` per cell into `std::vector<std::size_t> sizes`;
  2. an exclusive scan into the offsets, using `std::exclusive_scan` (the number of cells is small);
  3. a parallel loop over cells that writes `permutation[offset + k]`.

  `staged_copies` is built serially afterwards from the staged lists, in cell order. Staged rows are few, so this keeps its current order. `cell_ranges` and `number_of_local_rows` come from `offsets` and `sizes`.
- [ ] **Step 4: Make the range write-back threaded** (`cell.set_range`, `cell.staged().clear()`) as a parallel loop over cells.
- [ ] **Step 5: Run the tests.** In both builds, the unit tests must give 158/158 plus the new test. The Python tests `regular_decomposition`, `hybrid_decomposition`, `cell_system`, `particle`, `lees_edwards` and `collision_detection` must pass.
- [ ] **Step 6: Commit** with the message "Build the store rebuild plan with Kokkos threads".

### Task 3: Parallel local resort classification (RegularDecomposition)

**Files:**
- Modify: `src/core/cell_system/RegularDecomposition.cpp:216-260` (`resort`, the local-cell loop)
- Test: `src/core/unit_tests/RegularDecomposition_test.cpp`

**Interfaces:**
- Consumes: `particle_to_cell(Particle const &)`, `fold_and_reset`, `MigrationStaging::stage_row`, `CellParticleStorage::drop_row` / `insert_staged_row`.
- Produces: unchanged `resort(bool, MigrationStaging const &)`.

- [ ] **Step 1: Write the test** `resort_moves_match_serial_order`. Use a 4x4x4 cell grid with 2000 particles at random positions and a fixed seed. Displace 20 % of them by up to one cell, mark 5 for removal, call `resort(false, staging)`, then commit. Assert:
  - every surviving particle is in the cell `position_to_cell` gives;
  - the removed particles are absent;
  - the staged-row order per target cell equals the order of a serial reference walk (cells in order, rows in order).
- [ ] **Step 2: Run it against the serial code.** It must pass.
- [ ] **Step 3: Split the loop into two phases.**
  - **Phase A** is a `parallel_for` over local cells, with a serial inner loop over the cell's rows. It runs `fold_and_reset` and writes `target[row]` into a `std::vector<int>` sized to the number of local rows. The values are: `-2` for pending-removed or in-place rows, `-1` for a non-local particle, else the target cell's index in `local_cells()`. Cells need an index for this: use their position in `local_cells()`. Do not store a pointer.
  - **Phase B** is the existing serial loop over cells and rows. It handles only rows whose `target[row] >= -1`, calling `stage_row`, `drop_row` and `insert_staged_row` exactly as now. Its order is the serial order.

  Check that `particle_to_cell` and `position_to_cell` are read-only.
- [ ] **Step 4: Run the tests.** Run `ctest -R RegularDecomposition_test` in both builds and with `OMP_NUM_THREADS=8`. The Python tests `regular_decomposition`, `lees_edwards`, `collision_detection`, `virtual_sites_relative` and `mpiio` must pass on 1, 2 and 4 ranks.
- [ ] **Step 5: Commit** with the message "Classify resort moves with Kokkos threads".

### Task 4: Parallel particle index and `set_index_map`

**Files:**
- Modify: `src/core/cell_system/CellStructure.cpp:362-438` (`set_index_map`) and `:661-690` (`rebuild_particle_index`, `index_ghost_particles`). `src/core/cell_system/CellStructure.hpp:328-336` (`update_particle_index`) may need a pre-sized variant.
- Test: `src/core/unit_tests/EspressoSystemStandAlone_test.cpp`

**Interfaces:**
- Produces: unchanged `m_id_to_store_row`, `m_unique_particle_views`, `m_unique_particles`, `m_pack_index_to_store_row`, bond counts and `m_cached_max_local_particle_id`.

- [ ] **Step 1: Write the test** `ghost_index_first_row_wins`. Use a single rank, a small periodic box and one cell per dimension, so that one particle has several ghost images, plus particles near the boundary. Assert:
  - `get_local_particle(id)` returns the local row for every local id;
  - for a ghost-only id, it returns the lowest ghost row with that id;
  - `unique_particles` holds every local row in order, then each ghost row that the index resolves to, in row order.
- [ ] **Step 2: Run it against the serial code.** It must pass.
- [ ] **Step 3: Rebuild the index in parallel.**
  - `rebuild_particle_index`: run a `parallel_reduce` for the maximum id over all rows, resize `m_id_to_store_row` once (filled with `no_store_row`), then run a `parallel_for` over local rows that writes `map[id] = row`. Ids are unique among local rows.
  - `index_ghost_particles`: run a `parallel_for` over ghost rows that skips local ids and does `Kokkos::atomic_min` on `map[id]`. `no_store_row` must compare greater than every row; if it is `-1`, use a sentinel of `INT_MAX` while indexing and map it back afterwards. A minimum row reproduces "first ghost wins".
- [ ] **Step 4: Run `set_index_map` in parallel.**
  - The local prefix is a `parallel_for` that fills a pre-sized `unique_particle_views`.
  - A `parallel_reduce` with a small reducer struct produces `max_id` and the pair, angle and dihedral bond counts. The sums are integers, so the result is independent of the order.
  - The ghost suffix is a `parallel_scan` over the ghost rows with the predicate `map[id] == row`. It writes each view to its scanned slot.
  - The `unique_particles` pointer fill and the `m_pack_index_to_store_row` fill are `parallel_for` loops.
  - Fix the stale `// parallelized index_map` comment at `CellStructure.hpp:1151` if needed.
- [ ] **Step 5: Run the tests.** Run all unit tests in both builds and with `OMP_NUM_THREADS=8`. Run the full non-long Python suite in maxset and assert (`ctest -L python_test -LE long -j8`, one build at a time).
- [ ] **Step 6: Commit** with the message "Build the particle index and pack map with Kokkos threads".

### Task 5: Thread-count independence check

**Files:**
- Modify: `/tikhome/weeber/.claude/jobs/9462c5f9/tmp/r2/scripts/bitwise.py` (local tool, not committed), or add `testsuite/python/thread_count_independence.py` if a committed test fits the suite's conventions
- Test: the same

- [ ] **Step 1: Extend the bitwise check.** Add an LJ system of 4000 particles with resorts every few steps (skin 0.1, Langevin thermostat) and periodic ghost images. Run it with `OMP_NUM_THREADS=1, 2, 8` and compare the hashes of pos, v, f and id order.
- [ ] **Step 2: Run it.** The hashes must be identical for all thread counts and equal to the hashes recorded at the commit before Task 1. Record those baseline hashes before Task 1 starts.
- [ ] **Step 3: Commit** the Python test if one was added.

### Task 6: Measure on ant

- [ ] **Step 1: Benchmark on ant.** Use the protocol of `ant:~/2026-10-28-bottlenecks/studies/pr/bench-eliminate-particle.md`: build the new head and compare it with the previous head 9c1d192001 and with base 2f61d7562c. Sets: LJ 1000 and LJ 10000 per core, P3M 1000. Layouts: 1x1, 1x8, 1x16, 1x32, 1x64, 8x8, 64x1. Use 2 passes, plus a Caliper profile at 1x16 LJ 10000 for the resort and rebuild regions. Use `ep_insert.py` to work around the O(N²) setup at 1x64.
- [ ] **Step 2: Record the results.** Append them to `bench-eliminate-particle.md` on ant and to the local copy under `.claude/reviews/`.
