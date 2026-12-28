# Changelog

All notable changes to Enumlib.jl. SemVer commitment begins with v0.2.0 (Phase 12 lock in `docs/notes/v0.2-plan.md`).

## Unreleased

### Performance

- **The multinomial hash and unhash used by `:multinomial` and `:multinomial_restricted` allocate less and look up binomial coefficients in a table.** The crossing-out loop reused buffers, recovered inverse-colex positions from the previous choice, and kept every rank unchanged. Output is unchanged.

## v0.6.0 — 2026-12-03

### Performance

- **`algorithm = :exhaustive` is 5–37× faster.** Its loop over all colorings used an index whose number of dimensions is known only at run time, so every step allocated. It now steps a vector of base-k digits. Output is unchanged. FCC binary at volumes 1–12 is 5× faster, FCC ternary at 1–8 10×, and HCP ternary at 1–5 37×.

### Breaking

- **The parent cell must be primitive, and `enumerate_structures`, `count_inequivalent` and `estimate_cost` now check it.** The enumeration assumes the parent's basis generates every translation of the multilattice with its site labels (Hart and Forcade 2009, Appendix), and nothing checked this. A supercell entered as the parent was enumerated as if it were primitive, so structures of the smaller cell were counted again: fcc entered as a 4-site simple cubic cell gave 5 and 49 structures at 4 and 8 sites, of which only 2 and 37 need that many sites. Such a parent now raises an `ArgumentError` naming the extra translation. The check uses the site labels, so a cell that is not primitive as a set of points but whose sublattices carry different `allowed_labels` (rocksalt-like) is accepted. One test case changes: the full Heusler cell with Y and Z both labeled `{2}` is twice its primitive cell, so its Fortran counts (3, 7, 30, 156, 342 at volumes 1 to 5) included smaller-cell structures, and it is now rejected. Found in an audit of Hart and Forcade, PRB 80, 014120 (2009).
- **`enum.x` accepts a non-primitive parent with a warning**, as the Fortran `enum.x` did, while the Julia functions above reject it. The Fortran code kept the extra translations on purpose (26 Oct 2009, for UNCLE's surface cluster expansions), and pymatgen's `EnumlibAdaptor` writes its structure to `struct_enum.in` as given, including doping supercells and conventional cells. The warning names the extra translation and says that the list includes structures that also fit in a smaller cell.

### Fixed

- **Wrong symmetry operations on large parent cells (issue #4).** pymatgen's doping test passes a 1×2×3 supercell of LiFePO₄ with 24 Fe sites, and `enum.x` failed with "No dset match". The cause was in Spacey, which compared a fractional mismatch with a Cartesian tolerance and so returned 96 operations instead of 48. Fixed in Spacey 0.9.2, now the minimum version. The input now gives 1 structure (with the warning above).

## v0.5.0 — 2026-11-21

### Performance

Output is unchanged by all of these: the same structures, in the same order, with the same orbit sizes, checked against the previous code on FCC, BCC, HCP and site-restricted multilattices, and locked by new checksum tests of the output lists.

- **Supercell symmetry reduction is 5–370× faster.** Finding the symmetry-inequivalent supercells of each volume compared every pair of Hermite forms, so its cost grew with the square of their number. It now takes each supercell not yet classified, applies every rotation, brings the result to Hermite form and looks it up in a table of the list, so the cost grows linearly. On FCC, `enumerate_hnfs` for volumes 1–24 went from 2.57 s to 0.018 s, and `count_inequivalent` for ternaries at volumes 1–20 from 1.25 s to 0.24 s. The Hermite form now comes from NormalForms.jl's `hnfc!` with its positive off-diagonal convention, which is Enumlib's own, instead of a second, hand-written routine (about 5× slower per call than that routine, which does not matter at this cost).
- **`RadiusBound` selection is 30–300× faster**, by the same change. On FCC with ratio 3.0 and volumes up to 32 it went from 42.6 s to 0.28 s.
- **The recursive-stabilizer tree is 1.3–1.6× faster.** At each level it tries every way of placing a color on the empty sites, in a fixed order, and it rebuilt each choice from its rank. It now steps from one choice to the next, changing fewer than two entries on average. FCC binary at volume 20, all concentrations: 12.9 s to 7.6 s.
- **The super-periodicity test is 1.1–1.4× faster.** It built a translated copy of the coloring for every translation, and now compares entry by entry and stops at the first difference.
- **The resource check before an enumeration is about 2× faster.** `enumerate_structures` calls `estimate_cost` first, and that took about a quarter of an FCC binary run over volumes 1–16. Supercells with the same Smith-form diagonal share the subgroups of their translation group, so these are now computed once per diagonal instead of once per supercell (24 diagonals among 271 FCC supercells). The orbits of each symmetry operation are now counted in a reused buffer, and their member lists are built only when sites have restricted labels. Counts are identical. Warm minimum of five, the check alone: 219 → 100 ms (FCC binary 1–16), 31 → 20 ms (FCC ternary 1–10), 93 → 55 ms (BCC binary 1–14). Whole default runs: 837 → 706 ms, 100 → 87 ms and 193 → 159 ms. `aperiodic_orbit_count` takes an optional `subgroup_cache` keyword for callers counting many supercells.
- **`write_struct_enum_out` is about 4× faster.** It computed the Smith form of the supercell for every structure, and built each output line as a string before printing it. The Smith form is now computed once per supercell and each line is printed directly. Writing the 10,850 FCC binary structures of volumes 1–12 went from 46 ms to 12 ms. The file is byte-identical.
- **The standalone `enum.x` no longer compiles the enumeration on every call.** The app keeps native code only for what is compiled while it is built, and the conda-forge recipe turns off the package's own precompile workload because it crashed the build. That `enum.x` spent about 6.5 s compiling on every call: 7.3–9.2 s per run on the benchmark inputs. The app build now runs an example (`build/precompile_app.jl`: `enum.x`, `polya.x` and `makestr.x` on three small inputs) and keeps the code it compiles, so the same inputs take 1.1–2.9 s, of which about 0.85 s is starting the Julia runtime. Output is byte-identical.

### Breaking

- **`RadiusBound` now measures a supercell by the mean length of its Minkowski-reduced basis vectors** (new exported function `mean_reduced_length`), compared as a ratio to the parent's value, instead of by `avg_cell_radius`. The old measure, the mean distance from the center of the reduced cell to its corners, depends on which reduced basis is chosen: when reduced vectors tie in length a lattice has several reduced bases with different body diagonals. A supercell and its rotated copy could then fall on opposite sides of the cut, so the selection kept part of a symmetry class and gave that class a degeneracy counting only the copies kept. On FCC, among all HNFs up to volume 16 and all lattice rotations, the old value differed between a supercell and its rotated copy in 16,512 of 142,080 pairs, and FCC 2.5/16, FCC 3.0/32, BCC 3.0/24 and BCC 2.5/20 each had classes cut this way. In 3D the reduced lengths are the successive minima of the lattice, so the new measure is the same for every rotated copy and whole classes are kept or dropped. The same `max_radius_ratio` now keeps more supercells (FCC 2.0 up to volume 20: 50 classes, was 32). `avg_cell_radius` itself is unchanged, as is the radius in POSCAR headers and archive filenames.

### Added

- **`site_positions(hnf, parent)`**, the position of every site of a supercell as fractional coordinates of the supercell vectors, in labeling order, so site `i` carries `s.labeling[i]`. It is the public name for the internal `supercell_fractional_positions`, which `to_poscar` and `from_poscar` use, and it is what any rule depending on where atoms sit (neighbor shells, local charge balance) needs. Tutorial 05 and the Bublikov cross-check now use it.
- **Charges by element: `ConcentrationRange(sites; charges = Dict(:Na => 1, :Fe => 3, :O => -2))`.** The full range over the species of `sites`, restricted to neutral compositions, with the charges resolved through `species_symbols(sites)`. A charge vector has to follow the label order, which with atomic symbols is the order elements first appear in the `Sites`, and a mismatch silently selects the wrong compositions; the by-element form errors on a missing or unknown element instead. The vector form is unchanged.

## v0.4.2 — 2026-10-23

### Performance

- **The recursive-stabilizer tree is 14–43× faster on large symmetry groups.** At every node it checked each operation of the stabilizer by building that operation's location vector from scratch: two fresh arrays, a site-mask lookup per position, and every rank a sum of binomial coefficients, each computed by repeated division. Binomial arithmetic alone was half the run time. The check only needs to know whether the permuted partial precedes the current one, and since each color's rank is a colex rank, that is settled by the highest position where the two differ; it now scans down from the top, reads the permuted partial through the permutation instead of copying it, and stops at the first difference. Branch decoding uses a binomial table built once per call. Output is byte-identical — the same structures, in the same order, with the same orbit sizes — across single-lattice, multilattice, site-restricted and charged cases. On Bublikov's 32-cation rocksalt cube (3072 symmetry operations), the 404,582 Na₁₆Fe₁₆ orderings took 12,514 s before and 292 s after, and the rate no longer falls as the problem grows.

## v0.4.1 — 2026-10-22

### Added

- **Reading structures back: `from_poscar` and `EnumeratedStructure(e, cell, positions, labels)`.** The converse of `to_poscar`. Both return the structure of an enumeration that a given structure is equivalent to, whatever basis, symmetry image, translation or atom order it arrives in. `from_poscar` reads any POSCAR (VASP 4 or 5, Direct or Cartesian, negative scale, Selective dynamics), mapping species to colors by position or by `species_symbols`. The constructor is the common end point for readers of other formats (extxyz, ASE databases), which only have to produce the arrays. Matching is a dictionary lookup on a canonical form (the minimum over the parent space group and the supercell translations); `structure_lookup(e)` builds the dictionary once for bulk reading. Prompted by matching the 47,720-structure six-species FCC dataset of Waters and Rondinelli ([doi:10.5281/zenodo.20302412](https://doi.org/10.5281/zenodo.20302412)) to Enumlib's own enumeration of the same space.
- **Charge-neutral enumeration.** `ConcentrationRange(bounds; charges = [...])` takes one integer charge per label (vacancy = `0`) and keeps only the globally neutral compositions. Neutrality depends only on the counts, so the filter sits in `concentrations_in_range`, and enumeration, `count_inequivalent`, `estimate_cost` and the partition-count limit all see the same filtered list; no coloring algorithm changed. It is a global condition only — local rules such as Pauling's electrostatic valence rule are not applied. Prompted by D. N. Bublikov's NaCl-type superstructure code ([dmitry-bublikov/NaCl-superstructure-simulator](https://github.com/dmitry-bublikov/NaCl-superstructure-simulator)), which enumerates exactly these compositions.
- **`ConcentrationRange(k; charges = nothing)`**, the full range over `k` species — so "every neutral composition" is `ConcentrationRange(4; charges = [1, 3, 0, -2])`. Used internally wherever the full range was spelled out.
- **`read_struct_enum_in` warns when the d-vectors look fractional.** d-vectors in `struct_enum.in` are Cartesian, in the lattice vectors' units; pasting a POSCAR's Direct coordinates instead collapses every atom into a ~1-unit box, and symmetry detection then fails with an unhelpful dset-match error or finds only the identity. The reader now warns when there are at least two sites, every coordinate lies in [0, 1], and the shortest lattice vector is longer than 2. Prompted by a user's 52-site cell that the Fortran `enum.x` enumerated with only the identity operation (44 structures where 6 are distinct).
- `write_struct_enum_out` annotates each concentration `Type` line with its charge when the range carries charges, as a trailing comment; the header's line count is unchanged, so `makeStr.py` still finds the data rows.
- **Tutorial 05, charge-balanced rocksalt superstructures.** Reproduces Bublikov's NaFeO₂ example: neutral compositions with `ConcentrationRange(k; charges)`, Pauling's rule applied as a filter on the enumerated representatives (it picks out α-NaFeO₂), and his 32-cation cube selected with `ExplicitHNFs`. The concentration explanation page gains a section on why neutrality depends only on the composition, and the pymatgen-interop page now states that `struct_enum.in` d-vectors are Cartesian and gives the conda-forge install (`conda install -c conda-forge enumlib.jl`).
- **A cross-check against Bublikov's code** (`test/test_bublikov_cf32.jl`). On his 32-cation rocksalt cube, for NaFeO₂ and five Li/Mg/Fe oxides, the number of Pauling-balanced orderings (120 to 2112) and the number of symmetry-distinct ones (3 to 9) agree exactly with his published example files, using Enumlib's own symmetry permutations of the cube.
- More tests of the charge filter: orbit sizes on a fixed cell add up to every neutral labeling of it; relabeling species, scaling charges or flipping their signs leaves the structures unchanged; charges that can never balance give an empty result without error; and a vacancy label shared by both sublattices takes its charge on either.

### Fixed

- **`enum.x` refused inputs with many compositions.** It ran the enumeration with the API's partition-count limit (100 compositions per cell size), so a multilattice input with several species — a rocksalt high-entropy carbide with five metals and carbon at n = 4 has 1287 compositions of its 8 sites — stopped with an error about `ConcentrationRange` bounds and `partition_threshold`, neither of which a `struct_enum.in` user can set. This happened both without a concentration block (where the reader synthesizes the full range) and with a wide one. The Fortran `enum.x` has no such limit, so the drop-in no longer applies it; the memory-budget check still does. Found by running a user's HEC input.
- **The concentration explanation page gave the partition-count limit's default as 50.** It is 100.
- **The error for a `part`-mode `struct_enum.in` said only that the mode was "being sunset".** It now explains that the Fortran `part` mode also merges structures that differ only by swapping species (AAAB with BBBA), which is wrong when the labels are different elements, and tells the user to change the line to `full list of labelings`. Found when a user's high-entropy-carbide inputs, written for the Fortran in `part` mode, were rejected.
- **`count_inequivalent` treated any full-bounds `ConcentrationRange` as unrestricted** and skipped the per-composition count. That was exact while bounds were the only constraint a range could carry; with charges it would have counted every composition (96 instead of 5 for the rocksalt example at n = 4). The shortcut now applies only to ranges without charges.

## v0.4.0 — 2026-09-01

### Breaking

- **`enumerate(parent, sites; …)` is now `enumerate_structures(parent, sites; …)`.** The old name extended `Base.enumerate`, giving a Base iterator function an unrelated meaning. It was not type piracy — both argument types belong to this package — but it forced the package's own code to write `Base.enumerate(...)` in `src/io/struct_enum.jl` just to get the iterator back, which is a fair sign the overload was costing more than it bought. Suggested by @goerz during registration review ([General#166515](https://github.com/JuliaRegistries/General/pull/166515)). There is no deprecation shim: `enumerate` now means what Base means by it, and nothing else. Call sites need the new name; nothing else about the signature or behaviour changed.

### Removed

- **The `papers/` directory.** It held eight published journal PDFs — 7.2 MB of a 9.7 MB source tarball that every `Pkg.add("Enumlib")` downloaded, and most of the package's total weight. Several were written by other people, and none of them are ours to redistribute under this package's MIT license. All are now cited by DOI in the README, and Hart's own papers are linked to their freely readable copies at bsg.byu.edu. Raised by @goerz in the same review.

### Fixed

- **The README's quick-start example could not run.** It still described a "v0.2 pre-release" and used the pre-v0.3 API: `Spacey.pointGroup` (renamed `pointgroup` in Spacey 0.9), and `getSymInequivHNFs` / `getFixingOps` / `getPermG` / `getUniqueColorings`, all unexported since v0.3. It also told readers the package was unregistered, pointed `Pkg.develop` at `path =` instead of `url =`, hardcoded `0.3.8` into a `/releases/latest/` download URL that breaks at every release, and cited four papers through `msg.byu.edu` links that all return 404 (the group's domain moved to `bsg.byu.edu`). Rewritten, and every example in it was executed before being committed.
- **`docs/src/how-to/write-poscars-for-dft.md` showed a `to_poscar` call that throws** — `super_periodic` is a required keyword and the example omitted it. The how-to code blocks are `julia` rather than `jldoctest`, so nothing executed them; that is worth revisiting more broadly.

### Added

- **`RELEASING.md`**, documenting the release order: register first, let TagBot create the tag after the registry merges, and let the binary build follow from that tag push. The previous practice of tagging before registering is unsafe — a commit submitted for registration may need amending, leaving a tag pointing at something that was never registered. Also noted by @goerz.

## v0.3.9 — 2026-08-29

### Fixed

- **`MinkowskiReduction` had no `[compat]` entry, which blocked registration in the General registry.** The v0.1.0 registration attempt ([General#154300](https://github.com/JuliaRegistries/General/pull/154300), 2026-04-29) failed AutoMerge on exactly this guideline — every non-stdlib dependency needs an upper-bounded compat entry — and was never followed up, so the bot auto-closed it as stale on 2026-06-09 and the package has been unregistered since. Now `MinkowskiReduction = "1"`, which is what actually resolves (1.5.0): Spacey 0.9 constrains it to `1.2.0 - 1`, so the registered 2.x and 3.x were never reachable. Suite passes unchanged.

## v0.3.8 — 2026-08-19

### Changed

- **The bundled binaries no longer carry a plotting stack.** `Spacey` declared `Plots` in its `[deps]` without referencing it anywhere in `src/` or `test/` — a vestigial dependency that nevertheless pulled GR, Qt6, Cairo, FFMPEG, X11 and fonts into Enumlib's dependency closure, and therefore into the PackageCompiler app. In the conda-forge build of v0.3.7 that closure accounted for **0.60 GiB of a 1.41 GiB package (42%)** and all 79 of its static libraries, the latter being an obstacle to conda-forge packaging. Fixed upstream in [Spacey 0.9.1](https://github.com/glwhart/Spacey.jl); this release picks it up. `Plots`, `GR`, `GR_jll`, `Qt6Base_jll`, `Cairo_jll`, `FFMPEG_jll` and the Xorg JLLs are all gone from the manifest. Compat was already `Spacey = "0.9"`, so only the manifest changed. Full suite passes unchanged (2662 tests).

  Note for the record: v0.3.7's `include_lazy_artifacts = false` was aimed at this same bloat and had **no effect** — those artifacts were eager dependencies of Plots, not lazy ones. The dependency itself had to go.

## v0.3.7 — 2026-08-18

### Fixed

- **Linux binaries would not start on anything older than glibc 2.38.** Built on `ubuntu-latest` (glibc 2.39), the bundled runtime carried a `libstdc++.so.6` requiring `GLIBC_2.38`, so `enum.x` failed immediately on RHEL/Rocky 8–9, on typical HPC login and compute nodes, and in conda-forge's test image (glibc 2.34) with `/lib64/libc.so.6: version 'GLIBC_2.38' not found`. Surfaced by the conda-forge staged-recipes CI, not by local testing — the macOS build was unaffected and is what had been exercised by hand. The linux artifact is now built inside `quay.io/pypa/manylinux_2_28_x86_64` against the official Julia tarball, which brings the whole bundle down to a **`GLIBC_2.17`** floor (the executables themselves need only 2.14; the ceiling comes from a bundled `libglib-2.0.so`). A new release-workflow step walks every shared object and executable in the app and fails the build if anything requires a symbol above 2.28, so this cannot regress unnoticed. macOS and Windows were never affected.

### Changed

- **`create_app` no longer includes lazy artifacts.** `include_lazy_artifacts = true` pulled Qt, X11 and GR artifacts into the bundle that nothing in Enumlib's dependency closure loads, including 79 static libraries. Now `false`. Note this did **not** meaningfully reduce download size (424 MB vs ~417 MB for linux-x86_64) — `lib/julia/sys.so` at 551 MB dominates the bundle, so the artifacts were never the bulk.

## v0.3.6 — 2026-08-15

### Fixed

- **The standalone binaries shipped without any license text.** `create_app` bundles the third-party artifact licenses under `share/julia/artifacts/*/share/licenses/`, but not the application's own, so every release tarball to date distributed MIT-licensed code and a bundled Julia runtime with no copy of the MIT terms. The app bundle now carries `LICENSE` at its root plus a `NOTICE` pointing at the bundled components' licenses, and the release smoke test fails the build if `LICENSE` is absent. Found while preparing the conda-forge recipe, whose `license_file` requires the file to exist in the source archive.

## v0.3.5 — 2026-08-15

### Fixed

- **Released binaries reported their version as `nothing`.** `enum.x --version` in the v0.3.4 (and v0.3.3) downloads printed `enum.x (Enumlib.jl) nothing` instead of a version number — reported by @shyuep and reproduced against the published macOS tarball. Cause: `pkgversion` has no package `Project.toml` to read inside a PackageCompiler app, and it *returns* `nothing` rather than throwing, so the `try`/`catch` around it never fired and `string(nothing)` produced the literal text. The version is now resolved once at precompile time into a `const`, where the Project.toml is present, and frozen into the app image. The `Enumlib.jl` token itself was always correct, so pymatgen's engine detection was unaffected — only the reported number was wrong.
- **The release smoke test could not have caught it.** `build/build_app.jl` asserted only that `--version` output contained `Enumlib.jl`, which `(Enumlib.jl) nothing` satisfies. It now also asserts the exact version string from `Project.toml`, so a build that misreports its version fails on the runner instead of shipping.

### Documented

- **Standalone binary install instructions** in the README: the three bundled executables, the `.sha256` assets, and a note that no `LD_LIBRARY_PATH` / `DYLD_*` variable is needed because the executables resolve their bundled libraries relative to their own path. Also documents the macOS Gatekeeper quarantine that affects browser downloads, and the one-line `xattr -dr com.apple.quarantine` fix. The binaries are not yet code-signed or notarized.

## v0.3.4 — 2026-08-14

### Added

- **`makestr.x` — VASP POSCAR generation from `struct_enum.out`.** The third and last executable the Fortran `enumlib` shipped now has a Julia counterpart, so Enumlib.jl covers the whole conda-forge feedstock rather than just the enumeration half. `Enumlib.makestr_main` (`bin/makestr.jl`) reads `struct_enum.out` via the new `read_struct_enum_out`, rebuilds each listed structure as a `ParentLattice` + `HNF` + `EnumeratedStructure`, and writes one POSCAR per structure as `vasp.<n>` — the naming pymatgen's `EnumlibAdaptor` globs for. Structures are written with `to_poscar` rather than a separate geometry path, so a POSCAR from `makestr.x` is byte-identical to the one the enumeration itself would produce; a regression test asserts exactly that across a whole enumeration. Selection follows the file's own 1-based `start` column, and a range beginning at `0` is read as the Fortran `makestr.x` 0-based convention and shifted — so `makestr.x struct_enum.out 0 N-1` (how pymatgen invokes the Fortran binary) and `-input struct_enum.out 1 N` (how it invokes `makeStr.py`) select the same structures. Options: `-input FILE`, `--species A,B,…`, `--include-superperiodic`, `-h`, `-V`. Verified end-to-end that `pymatgen.io.vasp.inputs.Poscar.from_str(data, index_species)` parses every generated file, which is precisely how `EnumlibAdaptor` consumes them.
- **`read_struct_enum_out`.** Parses a `struct_enum.out` file back into `(; parent, k, nD, latdim, structures)`, each structure carrying its `HNF`, labeling, orbit size, and supercell volume. Anchored on landmark lines rather than fixed offsets, since the header block grows when a concentration restriction is present.

## v0.3.3 — 2026-08-14

### Added

- **Fortran-compatible `struct_enum.in` / `struct_enum.out` I/O and a drop-in `enum.x` (Phase 9).** `read_struct_enum_in` parses the Fortran `struct_enum.in` format and `write_struct_enum_out` emits `struct_enum.out` alongside the Fortran-style progress table, so `bin/enum.jl` behaves like the Fortran `enum.x`: read the input from the working directory, enumerate, write the output. pymatgen's `EnumlibAdaptor` drives it unchanged — the file contract is identical and `makeStr.py` is reused, so only `enum.x` is swapped. Reader-to-enumerate parity is asserted against the suite's Fortran-anchored reference counts across fcc binary/ternary, hcp binary/ternary, diamond, zinc-blende, half- and full-Heusler, and perovskite corpora, including multilattice-plus-multinary cases; the deliberate Regime-C divergences from Fortran are documented rather than asserted.
- **`enum.x --version` / `-V`.** Prints one identifying line — `enum.x (Enumlib.jl) <version>` — and exits without reading `struct_enum.in`, so it works from any directory. This is the token downstream tools probe to distinguish the Julia engine from the legacy Fortran `enum.x`, which has no `--version`: pymatgen's `EnumlibAdaptor` uses exactly this check to decide whether to recommend Enumlib.jl.
- **Pre-compiled standalone `enum.x` / `polya.x` binaries.** `.github/workflows/release.yml` builds the PackageCompiler app on a `v*` tag and attaches a per-platform tarball plus `sha256` to that tag's Release, so users and packagers can download a working `enum.x` without installing Julia. Built for linux-x86_64, macos-aarch64, and windows-x86_64; `workflow_dispatch` builds the same artifacts without publishing, for validating a build. The CLI implementations moved into the package as `Enumlib.enum_main` / `Enumlib.polya_main` (`src/cli.jl`) because `create_app` compiles functions rather than scripts, with `bin/enum.jl` / `bin/polya.jl` reduced to thin wrappers — so the script and compiled paths run identical code. First measured sizes: 417 MB compressed for linux-x86_64, 289 MB for macos-aarch64.
- **`enum.x` / `polya.x` accept the Fortran positional input filename.** Both Fortran drivers read argument 1 as an optional input file defaulting to `struct_enum.in`; ours previously only ever read `./struct_enum.in`. This is load-bearing rather than cosmetic — conda-forge's `enumlib` feedstock tests the package with `enum.x struct_enum.in.fcc`. The Fortran's legacy second argument (`origCrossOutAlgorithm`) is accepted, warned about, and ignored: it selected between two implementations of the same enumeration, and Enumlib.jl dispatches automatically, so no answer changes.
- **`bin/polya.jl` — counting-only CLI.** Reads `struct_enum.in` and reports how many symmetrically inequivalent derivative superstructures it describes via `count_inequivalent`, generating no structures and writing nothing: the job the Fortran `polya.x` (`driver_polya.f90`, a thin wrapper passing `polya=.true.` into the same kernel) did. Together with `enum.x` this covers both enumeration executables the conda-forge `enumlib` feedstock ships. The output layout is deliberately *not* a copy of the Fortran's — only the functionality is carried forward. Flags: `-V`/`--version`, `-h`/`--help`, and `--include-superperiodic`.

### Fixed

- **`count_inequivalent` counted label-restricted sites as unrestricted.** The Pólya / Burnside call passed a single scalar `k` — the *global* label count — so every supercell position was treated as free to take any of the `k` labels. For heterogeneous `Sites` (per-site `allowed_labels`) that is the wrong group action, and the count came out orders of magnitude high: zinc-blende n=1–4 gave `16, 204, 2960, 64196` against the true `4, 11, 52, 290`; perovskite n=1–3 gave `875, 2272000, 6002278500` against `4, 15, 48`; half- and full-Heusler were wrong the same way — all while the docstring promised the count matches `length(enumerate(...))`. `estimate_cost` consumes the same count, so its `total_count` and the memory-budget gate were over-predicting on those inputs too. `test/data/polya_reference.csv` never caught it because all 40 rows are uniform-label cases. Fix: a coloring fixed by a permutation is constant on each cycle, so a cycle can only carry a label allowed at *every* position it visits — new label-restricted methods of `polya_count` / `aperiodic_orbit_count` take per-position `allowed_labels` and use `∏ |⋂ allowed_labels|`, or, at fixed concentration, the dynamic program over partial-multiplicity states restricted to each orbit's usable labels. `Polya._joint_orbit_partition` became `_joint_orbits`, returning orbit membership rather than only orbit sizes, since the intersection needs the members. Uniform `Sites` keep the scalar-`k` fast path, so the existing reference corpus is byte-identical. `test_struct_enum_io.jl` now asserts the Pólya count — not only the enumeration count — against all 39 locked reference rows, so every previously-broken family is pinned.
- **Unconstrained `ConcentrationRange` no longer iterates every composition inside `count_inequivalent`.** Summing per-concentration counts is exact, but it ran the dense dynamic-programming table once per composition of the site count into `k` parts: perovskite n=3 took 92 s and n=4 had not finished after 80 minutes. A range that leaves every species free over `[0, 1]` constrains nothing, so it now collapses to a single Burnside evaluation (exact — every coloring has exactly one concentration). This is the same shortcut v0.3.1 threaded *around* `count_inequivalent` for `estimate_cost` (see below); applying it inside the function means every caller benefits, notably `read_struct_enum_in`, which synthesizes a full-range `ConcentrationRange` for `full` mode. Consequence, documented in the docstring: with an unconstrained range, `breakdown = true` returns an empty `by_concentration`, because materializing it is precisely the per-composition walk being avoided — pass a narrower `ConcentrationRange` if you need that breakdown. `test_struct_enum_io.jl` runtime went from 600 s+ to 2.8 s.

## v0.3.2 — 2026-05-27

### Added

- **Tutorial 04 — Multilattice with per-sublattice concentration.** Worked walkthrough of a half-Heusler `XYZ` enumeration (X=(Na,K) binary, Y=fixed-Mg, Z=fixed-F) using the per-sublattice `Concentration(sites, per_sublattice)` constructor end-to-end.
- **How-to: Specify concentration per sublattice.** Recipe page for the per-sublattice constructor, with perovskite ABO₃ as the canonical example, gotchas list, and a "when to reach for it" comparison table (flat vs per-sublattice across Regimes A/B/C).
- **`extra_per_structure` kwarg on `write_enumeration_archive`** for per-config manifest fields.

### Changed

- **Tarball mtimes preserved.** `write_enumeration_archive` now shells out to the system `tar` for archiving so file mtimes are preserved in the archive (Tar.jl deliberately zeroes them for reproducibility). For a collaborator-facing deliverable, human-readable timestamps are more useful and we don't rely on tarball-hash reproducibility.
- **Docs scrubbed of version / chunk / review identifiers.** Tutorials, how-tos, explanation pages, and public docstrings now describe the present-tense capability rather than referencing release timing (`v0.3`, `as of v0.3`, `chunk 6`, `R50.2a`, `Phase 7 §7.6`, etc.). Version history lives in this CHANGELOG and `docs/notes/`; user-facing docs read like documentation of what exists.

### Fixed

- **CI deploy workflow nudged.** A docs-deploy trigger commit (818ed8c, then cea99bf) was needed to push the accumulated v0.3 documentation to `gh-pages`, since every v0.3 development commit had been tagged to skip CI per standing preference. Subsequent pushes deploy automatically as usual.

## v0.3.1 — 2026-05-23

### Added

- **Per-sublattice `Concentration` constructor for Regime C.** `Concentration(sites, per_sublattice)` lets users state per-dset-position composition ratios ("1:1 on A, 1:1 on B, fixed on O") directly instead of computing the global flat-vector by hand. Each row of `per_sublattice` is normalized within its sublattice (so `[1, 1]` and `[1//2, 1//2]` are interchangeable), summed across positions, and divided by `ndset(parent)` to produce the canonical flat-vector form. Strictly additive — the flat-vector constructor remains canonical and the new method delegates to it. Useful for perovskite, half/full Heusler with distinct sublattice species, spinel, and HEAs on multi-sublattice parents.
- **Real-world resource-check gate-firing test (v0.2-polish #3).** FCC binary `:exhaustive` at n=30 predicts 2.6 × 10^9 structures and ~230 GiB peak — the default 8 GiB budget refuses without the `memory_budget = 1` lever the existing gate tests use. Paired negative-counterpart test at n=18 confirms a moderate enumeration passes.
- **HF 2012 Table-1 per-HNF anchors (v0.2-polish #2).** Locked per-HNF count vectors for FCC binary 2:2 at n=4 (`[1,1,1,1,1,0,0]`) and 4:4 at n=8 (a 20-element vector). Includes an `include_superperiodic = true` companion for n=4 that pins the super-periodic policy behavior.
- **Pólya orbit-count reference table (v0.2-polish #1).** `test/data/polya_reference.csv` vendors 40 reference rows across FCC/BCC/HCP/Diamond binary, FCC ternary, and FCC binary fixed-concentration — both aperiodic (default) and `include_superperiodic = true` counts, cross-checked against HF 2008 and HF 2012 references. `test/test_polya_reference.jl` asserts the current `count_inequivalent` matches every row. Catches silent drift in cycle-structure / Burnside / Möbius math that the algorithm-side tests might compensate for.
- **Bench Section 6.** `:multinomial` vs `:recursive_stabilizer` at FCC binary 50% from n=14 to n=18 — locks the v0.3.1 finding that the bitmap wins 2.2-5.2× for fixed concentration when it fits the budget (gap widening with n), validating the existing 80%-of-budget pivot in `_multinomial_bitmap_fits`. No threshold tune needed.

### Fixed

- **`estimate_cost` regression at small n.** v0.3.0's `:auto` synthesized a full-range `ConcentrationRange` and passed it through to `estimate_cost`, which then iterated per-partition for `count_inequivalent` — at FCC binary n=4 unrestricted that took 5.5 ms vs 2 ms in v0.2. Fix: thread the user's original `concentration` and `algorithm` kwargs into `estimate_cost` (it has its own `:auto` branch); inside, when `:auto` synthesizes the full-range concentration, use the original (`nothing`) for the `count_inequivalent` call. `partition_count` also reports 1 for the synthesized case (consistent with the user not having asked for a concentration constraint). Section 1 of the bench is now back in line with v0.2 numbers.

### Documented

- **Wurtzite Fortran-corpus divergence resolved.** `docs/notes/chunk6.5-design.md` §11.4 updated: Fortran enumlib is wrong, Enumlib.jl is correct. Wurtzite's 6₃ screw maps cation₁ ↔ cation₂ and anion₁ ↔ anion₂ — preserves label-class structure, so it's a legitimate symmetry of the labeled structure. Fortran dropping it is an artifact of not supporting per-position `allowed_labels` in the first place. Migration guide (Phase 13f / later release) will document the count discrepancy for users moving from Fortran.

## v0.3.0 — 2026-05-22

### Changed

- **`:auto` dispatch defaults to `:recursive_stabilizer` for unrestricted enumeration.** When `enumerate(...)` is called without a `concentration` kwarg, `:auto` now synthesizes a full-range `ConcentrationRange` internally and routes to the tree. Bench Section 5 (`bench/results-20260522.txt`) measured the tree at ~2-3× faster than `:exhaustive` and using ~half the memory across FCC binary/ternary and HCP at sizes n=4–12 (e.g., FCC binary n=12: 280 ms / 429 MiB vs 497 ms / 1.05 GiB). The structure *count* is invariant; the per-orbit *canonical representative* differs between the two algorithms, so `to_labeling(e[i])` will not be byte-identical across the upgrade — same orbits, different reps. `:exhaustive` remains available as an explicit `algorithm =` choice. Regime C unrestricted (heterogeneous sublattices without `concentration`) still errors at validation, regardless of algorithm. Answers the question logged in `docs/notes/v0.2-plan.md` line 445.
- **`EnumerationCostEstimate.partition_count` for unrestricted `:auto` runs.** Now reflects the partitions of the synthetic `ConcentrationRange` (e.g. 35 for FCC binary at n=4: 5 partitions × 7 HNFs), where previously it reported 1. The `notes` field carries a "synthetic full-range ConcentrationRange" line so users reading the estimate understand the dispatch.
- **Docs revised** — Algorithm overview, dispatch/cost-gate page, exhaustive-2008 page, recursive-stabilizer-2017 page, pick-an-algorithm how-to, estimate-cost how-to, tutorial 01, and the `enumerate(...)` docstring all updated to reflect the new default. The bench README's Section 5 entry documents the surprise result.

## v0.2.1 — 2026-05-19

### Added

- **Chunk 6.5a — `:multinomial_restricted` algorithm.** HF 2012 §A.1: the bitmap variant for heterogeneous sublattices (Regime C), implemented as a linear iteration over the full multinomial space with a lazy `site_mask` check per slot. Same bitmap layout and crossing-out machinery as `:multinomial`, plus the mask filter. Users opt in explicitly via `algorithm = :multinomial_restricted`; cross-validated against `:recursive_stabilizer` count-by-count on the zinc-blende / half-Heusler (Y=Z={2}) / perovskite corpus.

### Changed

- **`:auto` dispatch for Regime C still picks `:recursive_stabilizer`.** The linear-iteration `:multinomial_restricted` scales by the *full* multinomial space, not the valid subspace, so for sparse masks (the Heusler / wurtzite / perovskite family where most positions are inactive) the tree is much faster. A tree-walk variant that prunes at branching time — which would scale by valid subspace — is queued as a v0.3 perf-polish item. Until then, `:multinomial_restricted` is opt-in only.

## v0.2.0 — 2026-05-19

First release with a complete `enumerate(...)` public API, four production algorithms with auto-dispatch, multilattice support (Regime A, B, C), POSCAR roundtrip for DFT/MLIP workflows, and a full Diátaxis documentation site.

### Added

- **Public API.**
  - `enumerate(parent, sites; supercells, concentration, algorithm, ...)` — the top-level entry point. Returns an `Enumeration{D, Vector{Int8}}` indexable like a flat list of `EnumeratedStructure`s.
  - `count_inequivalent(parent, sites; ...)` — Pólya / Burnside count without materializing structures. Optional `breakdown = true` returns per-volume / per-HNF / per-concentration aggregates as an `InequivalentCount{D}`.
  - `estimate_cost(parent, sites; ...)` — predicts memory and structure count before enumeration. Drives the built-in resource-check gate inside `enumerate(...)`.
- **Types.** `ParentLattice{D}`, `Sites{D}`, `Site{D}`, `HNF{D}`, `Supercell{D}`, `SupercellSelection` (`VolumeRange`, `RadiusBound`, `ExplicitHNFs`), `Enumeration{D, L}`, `EnumeratedStructure{D, L}`, `Concentration`, `ConcentrationRange`, `SymmetryOp{D}`, `EnumerationCostEstimate`. Convenience constructors `Sites(parent, labels)` for uniform and per-position cases.
- **Algorithms.**
  - `:exhaustive` (HF 2008) — unrestricted enumeration via the `BitVector(k^n)` bitmap.
  - `:multinomial` (HF 2012) — fixed-concentration via mixed-radix-hash crossing-out.
  - `:recursive_stabilizer` (Morgan-Hart 2017) — fixed-concentration tree, no bitmap, scales to high configurational freedom.
  - `:auto` — picks between `:multinomial` and `:recursive_stabilizer` from the predicted bitmap size against `memory_budget`; falls through to `:exhaustive` when no concentration is supplied.
- **Multilattice.** All three algorithms accept multilattice parents (`length(parent.dset) ≥ 2`). Regime A (single-site), Regime B (uniform `allowed_labels` across sublattices, HF 2009), and Regime C (heterogeneous `allowed_labels` — perovskite, half/full Heusler, wurtzite, zinc-blende families) all handled. Regime C currently uses `:recursive_stabilizer` only; `:multinomial_restricted` (chunk 6.5a) queued for v0.2.1.
- **POSCAR roundtrip (Phase 11).** `to_poscar(io, structure, parent, hnf; ...)` writes VASP-5+ format with a comment-line metadata header carrying an `energy_eV=` slot. `write_enumeration_archive(path, enumeration; ...)` produces a single `.tar.gz` bundle with a TOML manifest. `read_results(path)` parses energies from the filled-in POSCARs and returns `Dict{Int, Float64}`. `attach_results(enumeration, results)` merges energies back onto the enumeration for downstream cluster-expansion / MLIP fits.
- **Pólya / Burnside counting (chunk 7).** `Enumlib.Polya` submodule with `polya_count` and `aperiodic_orbit_count`. Möbius-inversion correction for aperiodic (non-super-periodic) orbits.
- **Enumeration resource check (chunk 7.5).** `EnumerationCostEstimate` + `EnumerationTooLargeError`. `enumerate(...; memory_budget, on_overflow)` refuses or warns before allocating an oversized bitmap; bypass with `skip_resource_check = true`.
- **Super-periodicity policy (chunk 6.2).** `include_superperiodic` kwarg on `enumerate`, `count_inequivalent`, and `estimate_cost`. Default is `false` (drop colorings fixed by a non-identity pure translation, matching HF 2008 step 5d). `true` returns the full Burnside orbit space.
- **Concentration ranges (chunk 6).** `ConcentrationRange` accepts per-species `(min, max)` fractional bounds. Internally decomposes to a list of integer-multiplicity partitions per supercell volume; `enumerate` runs the fixed-concentration algorithm once per partition. Partition-explosion guarded by `partition_threshold` (default 100, configurable with `on_partition_overflow = :warn / :ignore`).
- **Documentation (Phase 13).** Diátaxis site at `https://glwhart.github.io/Enumlib.jl/dev/`: tutorials (first enumeration, fixed-concentration, DFT training database), how-to recipes (multilattice, super-periodicity, resource-check, algorithm choice, etc.), reference (auto-generated from docstrings), and explanation (the four algorithms, dispatch, Pólya counting, super-periodicity policy). CI deploys to `gh-pages` on every push.
- **CI + coverage.** GitHub Actions matrix (Linux + macOS, Julia 1.11 + LTS). Codecov integration. Docs deploy + doctests in the same workflow.

### Changed (breaking — v0.3-prep items landed pre-v0.2.0)

- **`skip_preflight` → `skip_resource_check`.** Kwarg rename throughout `enumerate(...)` and the `EnumerationTooLargeError` constructor. The old name is *not* aliased; calls using `skip_preflight=` will error.
- **`EnumeratedStructure` field cleanup.** `labeling_degeneracy` removed (it was always equal to `orbit_size`, the genuine field added in R33). `hnf_degeneracy` removed from `EnumeratedStructure` and moved onto `Supercell` as `Supercell.hnf_degeneracy` — it's intrinsically a per-supercell property, not per-structure.
- **`Enumeration` show method.** "N structures" → "N configurations" to match the body-prose terminology settled on in Phase 13d.
- **Legacy radius-enumeration API removed.** `radiusEnumHNFs`, `getHNFColorings`, `radEnumByXcellRadius`, `getSymInequivHNFsByCellRadius`, `estimatedTime` and the `src/radiusEnumeration.jl` module gone. The chunk-4 `RadiusBound` supercell-selection path supersedes them.
- **Legacy `getPermG(h, fixingOps, LG::Vector{Matrix{Int}})` method removed.** The chunk-1-era pre-multilattice variant. The parent-aware `getPermG(h, fixingOps, parent::ParentLattice)` (R50.2b) is the only path now; single-lattice falls out as the degenerate case.

### Fixed

- **Chunk 6.5b/6.5c — Regime-C correctness.** Two bugs that affected multilattice enumeration with heterogeneous `allowed_labels`:
  - Super-periodicity check assumed `pG[1..n_total]` were translations; for multilattice the translation subgroup is `n_cells` long. Fixed by lifting super-periodicity to a single `_is_super_periodic` post-filter in `_enumerate_per_concentration` where `n_cells = volume(hnf)` is in scope. One implementation across both `:multinomial` and `:recursive_stabilizer`.
  - `_location_vector` ranked positions in the unfiltered set while `_descend!` ranked in the site-mask-filtered set; the two encodings disagreed at every depth where inactive sublattices interleaved with active ones, letting equivalent labelings through as canonical duplicates. Fixed by threading `site_mask` into `_location_vector`.
  - **Chunk 6.5c.** `_effective_parent(parent, sites)` sub-sets `parent.space_group` / `dset_perms` / `dset_shifts` to ops that respect the per-position `allowed_labels` equivalence classes. Closes a fragility in chunk 6.5b's per-supercell `_filter_perm_group_by_mask` workaround, which couldn't tell over-symmetric ops apart from legitimate ones after `getPermG`'s `unique!()` step had merged their site-permutations. Prerequisite for `:multinomial_restricted` (chunk 6.5a, v0.2.1).

### Deferred

- **Chunk 6.5a — `:multinomial_restricted` algorithm.** Bitmap-with-site-mask fixed-concentration enumeration for Regime C. Reserved kwarg today (errors with a clear message); the corpus testset asserts the gate fires. Land in v0.2.1.
- **Phase 9 — pymatgen / matsci / ASE integration.** Trigger condition unchanged: external production use of Enumlib + JuCE in DFT/MLIP workflows for several weeks, then schedule. Native Julia interop only useful for the subset of users writing Python interop — most users consuming POSCARs do their own pymatgen/ASE handling on the receiving end. Deferred to a later release.
