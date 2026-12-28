# FCC enumeration benchmark

[Andrew Cakebread](mailto:acakebread@massivehadron.com) · [Permuradix](https://github.com/acakebread/Permuradix) · [Massive Hadron](https://massivehadron.com)

Open [index.html](index.html) locally to play the recorded benchmark immediately. No Julia installation or dependency setup is needed for the replay. Press **Play benchmark** to watch all four versions progress, then switch implementations or export all 160 samples. To measure your own machine, use Julia and Git from the root of this PR checkout. The runner opens a new browser report and prints its path. Each job updates the bars after the output passes its checksum.

To test the exact GitHub PR version, use:

```sh
git clone https://github.com/acakebread/Enumlib.jl.git
cd Enumlib.jl
git fetch origin pull/7/head:pr7
git switch pr7
```

Then double-click `bench/speedups/fcc/index.html`. The recorded replay works directly from the checkout.

## Quick run

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. bench/speedups/fcc/run.jl --quick
```

This compares upstream with the resource check alone at binary volumes 12 and 16. It warms each case, then measures one round. Remove `--quick` for eight jobs and five timed rounds. Add `--no-open` to suppress browser launch. The completed HTML report is self-contained and can be copied out of the temporary directory.

## Compare all four versions

Fetch [PR #6](https://github.com/glwhart/Enumlib.jl/pull/6) once to make its codec available locally, then run the full comparison.

```sh
git fetch https://github.com/glwhart/Enumlib.jl.git refs/pull/6/head
julia --project=. bench/speedups/fcc/run.jl --all
```

Use a Git clone with upstream `9d40342` in its history. The runner extracts that revision and, with `--all`, codec revision `3cdb9f0` from local Git objects. For the two optimized resource-check runs, it overlays this checkout’s `src/algorithms/polya.jl` and `src/enumerate.jl` on those snapshots. Run from a clean, trusted checkout. There are no branch switches or server processes.

Each variant runs in a separate single-threaded Julia process with the same project dependencies. Compilation can take several minutes across four processes. The timer covers only `enumerate_structures` with the default algorithm and resource checks. A mismatch in count or ordered FNV-1a checksum stops the run. The checksum includes supercell ID, orbit size and every site label.

## Recorded example

| Version | Median of five batch totals | Speedup over upstream |
|---|---:|---:|
| Upstream | 5,968.9 ms | 1.00× |
| Resource check only | 3,162.1 ms | 1.89× |
| Codec only | 3,608.5 ms | 1.65× |
| Both changes | 707.9 ms | 8.43× |

![Playable eight-job comparison with both changes](preview.png)

All versions returned 147,371 structures across six equal-composition binary and two ternary jobs. The combined speedups at binary volumes 12 and 16 were **12.61×** and **12.60×**. The recorded runs used Julia 1.13.5 on Windows with one thread on a `znver2` CPU. They used separate checked-out projects and the same [batch script](https://github.com/acakebread/Permuradix/blob/382a006/submissions/Enumlib.jl/default_batch.jl). The live runner uses the same workloads and timing boundaries with temporary source trees. It computes the batch median from complete rounds. Workload mix and machine affect the results.

Unrestricted requests and site-specific label restrictions follow different counting paths. To time the estimate separately, including a concentration range and an unrestricted control, use [fixed_resource_check.jl](../fixed_resource_check.jl).
