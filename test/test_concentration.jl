using Test
using Enumlib

@testset "Concentration + multinomial enumeration (chunk 6)" begin

    # ---- Concentration construction & validation ----
    @testset "Concentration validation" begin
        # Canonical form
        c = Concentration([1//2, 1//2])
        @test c.fractions == [1//2, 1//2]
        @test n_species(c) == 2

        # Single-species rejected
        @test_throws ArgumentError Concentration([1//1])

        # Negative fraction
        @test_throws ArgumentError Concentration([-1//2, 3//2])

        # Doesn't sum to 1
        @test_throws ArgumentError Concentration([1//4, 1//4])

        # 1//3 + 1//3 + 1//3 sums exactly to 1//1 in Rational arithmetic — no float
        # rounding issues. Should construct cleanly.
        c3 = Concentration([1//3, 1//3, 1//3])
        @test sum(c3.fractions) == 1//1
    end

    @testset "concentration_ratio" begin
        c = concentration_ratio([15, 17])
        @test c.fractions == [15//32, 17//32]

        c2 = concentration_ratio([1, 1, 2])
        @test c2.fractions == [1//4, 1//4, 1//2]

        # Negative ratio rejected
        @test_throws ArgumentError concentration_ratio([-1, 2])
        # All-zero rejected
        @test_throws ArgumentError concentration_ratio([0, 0])
    end

    @testset "concentration_count" begin
        c = concentration_count([15, 17]; n_total = 32)
        @test c.fractions == [15//32, 17//32]

        # Mismatched n_total
        @test_throws ArgumentError concentration_count([15, 17]; n_total = 30)

        # Non-positive n_total
        @test_throws ArgumentError concentration_count([1, 1]; n_total = 0)
    end

    # ---- Per-sublattice Concentration constructor (v0.3 ergonomics) ----
    # Spec'd in `docs/notes/chunk6.5-design.md` §6 Q3. Lets users state
    # Regime C compositions per dset position instead of computing the
    # global flat-vector by hand. Strictly additive — the flat-vector
    # constructor remains canonical.
    @testset "Concentration(sites, per_sublattice)" begin
        # Perovskite ABO₃: A={0,1}, B={2,3}, three O sites all = {4}.
        # 1:1 on A, 1:1 on B, fixed O. Global: [1/10, 1/10, 1/10, 1/10, 6/10].
        p = ParentLattice([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
                          [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5],
                           [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1]),
                       Site([0.5, 0.5, 0.5], [2, 3]),
                       Site([0.5, 0.5, 0.0], [4]),
                       Site([0.5, 0.0, 0.5], [4]),
                       Site([0.0, 0.5, 0.5], [4])])
        c_psl = Concentration(sites, [[1, 1], [1, 1], [1], [1], [1]])
        c_flat = Concentration([1//10, 1//10, 1//10, 1//10, 6//10])
        @test c_psl == c_flat

        # Same problem via fractions instead of ratios — should land on the
        # same Concentration. Per-row normalization makes 1:1 and 1/2:1/2
        # interchangeable.
        c_psl_fr = Concentration(sites, [[1//2, 1//2], [1//2, 1//2], [1], [1], [1]])
        @test c_psl_fr == c_flat

        # Asymmetric per-sublattice ratios. A: 3:1, B: 1:1, O fixed.
        # Per cell: label0=3/4, label1=1/4, label2=1/2, label3=1/2, label4=3.
        # Sum=5; fractions = [3/20, 1/20, 1/10, 1/10, 3/5].
        c_asym = Concentration(sites, [[3, 1], [1, 1], [1], [1], [1]])
        @test c_asym == Concentration([3//20, 1//20, 1//10, 1//10, 3//5])

        # ---- Half-Heusler with distinct inactive species (X={0,1}, Y={2}, Z={3}) ----
        p_hh = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0],
                             [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25], [0.75, 0.75, 0.75]])
        sites_hh = Sites([Site([0.0, 0.0, 0.0], [0, 1]),
                          Site([0.25, 0.25, 0.25], [2]),
                          Site([0.75, 0.75, 0.75], [3])])
        @test Concentration(sites_hh, [[1, 1], [1], [1]]) ==
              Concentration([1//6, 1//6, 1//3, 1//3])

        # ---- Errors ----
        # Wrong number of dset positions.
        @test_throws ArgumentError Concentration(sites_hh, [[1, 1], [1]])

        # Wrong row length for a sublattice.
        @test_throws ArgumentError Concentration(sites_hh, [[1, 1, 1], [1], [1]])

        # Negative entry.
        @test_throws ArgumentError Concentration(sites_hh, [[1, -1], [1], [1]])

        # Row sums to zero.
        @test_throws ArgumentError Concentration(sites_hh, [[0, 0], [1], [1]])

        # ---- End-to-end: per-sublattice Concentration drives a real enumerate ----
        # The same perovskite n=1 enumeration computed via flat-vector and
        # per-sublattice Concentrations must produce the same count.
        n = 1
        c_check_flat = enumerate_structures(p, sites; supercells = VolumeRange(n:n),
                                  concentration = c_flat,
                                  skip_resource_check = true)
        c_check_psl = enumerate_structures(p, sites; supercells = VolumeRange(n:n),
                                 concentration = c_psl,
                                 skip_resource_check = true)
        @test length(c_check_flat) == length(c_check_psl)

        # ---- Regime A/B still works (single dset position) ----
        p_fcc = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0])
        sites_fcc = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        @test Concentration(sites_fcc, [[1, 1]]) == Concentration([1//2, 1//2])
        @test Concentration(sites_fcc, [[3, 1]]) == Concentration([3//4, 1//4])
    end

    @testset "multiplicities resolves cleanly or throws" begin
        c = concentration_ratio([15, 17])
        @test multiplicities(c, 32) == [15, 17]
        @test multiplicities(c, 64) == [30, 34]

        # Doesn't divide cleanly
        c_third = Concentration([1//3, 2//3])
        @test_throws EmptyEnumerationError multiplicities(c_third, 4)
    end

    # ---- ConcentrationRange ----
    @testset "ConcentrationRange validation" begin
        # Valid
        cr = ConcentrationRange([(0//1, 1//2), (1//2, 1//1)])
        @test n_species(cr) == 2

        # min > max
        @test_throws ArgumentError ConcentrationRange([(1//2, 1//4), (0//1, 1//1)])

        # No feasible — sum-of-lows > 1
        @test_throws ArgumentError ConcentrationRange([(3//4, 1//1), (3//4, 1//1)])
    end

    @testset "concentrations_in_range counts" begin
        # Binary at n=4 with full range: a=0..4, so 5 multiplicity vectors.
        cr = ConcentrationRange([(0//1, 1//1), (0//1, 1//1)])
        crs = concentrations_in_range(cr, 4)
        @test length(crs) == 5

        # Binary at n=10 with bounds (0, 1) per species: 11 multiplicity vectors.
        @test length(concentrations_in_range(cr, 10)) == 11

        # Ternary at n=20 wide bounds: 231 (per chunk-6 review table).
        cr_tern = ConcentrationRange([(0//1, 1//1), (0//1, 1//1), (0//1, 1//1)])
        @test length(concentrations_in_range(cr_tern, 20)) == 231
    end

    # ---- Charge neutrality on ConcentrationRange ----
    @testset "ConcentrationRange(k) shorthand and charges" begin
        @test ConcentrationRange(3) == ConcentrationRange([(0//1, 1//1) for _ in 1:3])
        @test ConcentrationRange(2; charges = [1, -1]) != ConcentrationRange(2)
        @test hash(ConcentrationRange(2; charges = [1, -1])) != hash(ConcentrationRange(2))
        @test_throws ArgumentError ConcentrationRange(3; charges = [1, -1])
        @test occursin("charges = [1, -1]", sprint(show, ConcentrationRange(2; charges = [1, -1])))

        # Binary +1/−1: neutral iff equal counts — one vector at even n, none at odd n.
        cr = ConcentrationRange(2; charges = [1, -1])
        @test [multiplicities(c, 6) for c in concentrations_in_range(cr, 6)] == [[3, 3]]
        @test isempty(concentrations_in_range(cr, 5))

        # Filtered list == unfiltered list minus the charged vectors, by brute force.
        q = [1, 3, 0, -2]
        for n_total in 1:12
            all_m = [multiplicities(c, n_total) for c in concentrations_in_range(ConcentrationRange(4), n_total)]
            neutral = [multiplicities(c, n_total)
                       for c in concentrations_in_range(ConcentrationRange(4; charges = q), n_total)]
            @test neutral == filter(m -> sum(m .* q) == 0, all_m)
        end

        # Charges by element resolve through the Sites' label order.
        sym_sites = Sites([Site([0.0, 0.0, 0.0], [:Fe, :Li, :Va]), Site([0.5, 0.5, 0.5], [:O])])
        @test ConcentrationRange(sym_sites; charges = Dict(:O => -2, :Va => 0, :Li => 1, :Fe => 3)) ==
              ConcentrationRange(4; charges = [3, 1, 0, -2])          # labels: Fe, Li, Va, O
        @test_throws ArgumentError ConcentrationRange(sym_sites; charges = Dict(:Fe => 3, :Li => 1, :O => -2))
        @test_throws ArgumentError ConcentrationRange(sym_sites;
            charges = Dict(:Fe => 3, :Li => 1, :Va => 0, :O => -2, :Cl => -1))
        @test_throws ArgumentError ConcentrationRange(Sites([Site([0.0, 0.0, 0.0], [0, 1])]);
            charges = Dict(:Na => 1, :Cl => -1))                       # integer labels

        # All-zero charges: the filter keeps everything.
        @test length(concentrations_in_range(ConcentrationRange(3; charges = [0, 0, 0]), 20)) == 231
    end

    @testset "Charge-neutral rocksalt enumeration" begin
        # Rocksalt: cations Li⁺ (0), Fe³⁺ (1), vacancy (2) on the fcc cation
        # sublattice; O²⁻ (3) fixed on the anion sublattice.
        p = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0],
                          [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1, 2]),
                       Site([0.5, 0.5, 0.5], [3])])
        q = [1, 3, 0, -2]
        is_neutral(s) = sum(q[l + 1] for l in s.labeling) == 0
        key(e, s) = (e.supercells[s.supercell_id].hnf, s.labeling)
        run(cr, n; kw...) = enumerate_structures(p, sites; supercells = VolumeRange(n:n),
                                concentration = cr, partition_threshold = 1_000_000,
                                skip_resource_check = true, kw...)

        # Hand counts. n = 1: one cation must balance one O²⁻ — no +2 cation, so none.
        # n = 2: the two cations must sum to +4, i.e. one Li and one Fe; the cation
        # sublattice is fcc, and fcc has two inequivalent 1:1 orderings at n = 2
        # (CuAu-type along [001], CuPt-type along [111]).
        cr_q = ConcentrationRange(4; charges = q)
        @test length(run(cr_q, 1)) == 0
        @test length(run(cr_q, 2)) == 2

        for n in 1:4
            filtered = run(cr_q, n)
            @test all(is_neutral, filtered)
            # Same set as enumerating every composition and filtering afterwards.
            unfiltered = run(ConcentrationRange(4), n)
            @test Set(key(filtered, s) for s in filtered) ==
                  Set(key(unfiltered, s) for s in unfiltered if is_neutral(s))
            # Both coloring algorithms that take a site mask agree.
            @test length(run(cr_q, n; algorithm = :multinomial_restricted)) == length(filtered)
            # Polya count sees the same filtered compositions.
            @test count_inequivalent(p, sites; supercells = VolumeRange(n:n),
                                     concentration = cr_q) == length(filtered)
            # The default path runs the resource check; its predicted total and
            # partition count must see the filter too.
            est = estimate_cost(p, sites; supercells = VolumeRange(n:n), concentration = cr_q)
            @test est.total_count == length(filtered)
            # partition_count sums over supercells, so divide out the supercell
            # count, recovered from the same estimate on the uncharged range.
            n_sc = estimate_cost(p, sites; supercells = VolumeRange(n:n),
                                 concentration = ConcentrationRange(4)).partition_count ÷
                   length(concentrations_in_range(ConcentrationRange(4), 2n))
            @test est.partition_count == n_sc * length(concentrations_in_range(cr_q, 2n))
            @test length(enumerate_structures(p, sites; supercells = VolumeRange(n:n),
                                              concentration = cr_q)) == length(filtered)
        end
    end

    @testset "Charge-neutral single-lattice binary" begin
        # FCC with +1/−1 labels: the neutral compositions are exactly 1:1, so the
        # charged full range must reproduce the pinned fixed-concentration counts
        # and give nothing at odd n — on every algorithm that takes a range.
        parent = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        cr_q = ConcentrationRange(2; charges = [1, -1])
        for n in 1:8, alg in (:auto, :multinomial, :recursive_stabilizer)
            got = length(enumerate_structures(parent, sites; supercells = VolumeRange(n:n),
                                              concentration = cr_q, algorithm = alg))
            want = isodd(n) ? 0 :
                length(enumerate_structures(parent, sites; supercells = VolumeRange(n:n),
                    concentration = concentration_count([n ÷ 2, n ÷ 2]; n_total = n),
                    algorithm = alg))
            @test got == want
        end
        @test length(enumerate_structures(parent, sites; supercells = VolumeRange(8:8),
                                          concentration = cr_q)) == 94   # HF 2012 anchor

        # Partition gate counts the filtered list: one neutral partition at n = 12,
        # where the uncharged full range has 13 and trips a threshold of 5.
        @test_throws PartitionExplosionError enumerate_structures(parent, sites;
            supercells = VolumeRange(12:12), concentration = ConcentrationRange(2),
            partition_threshold = 5)
        @test length(enumerate_structures(parent, sites; supercells = VolumeRange(12:12),
                     concentration = cr_q, partition_threshold = 5)) ==
              length(enumerate_structures(parent, sites; supercells = VolumeRange(12:12),
                     concentration = concentration_count([6, 6]; n_total = 12)))
    end

    @testset "Charge filter: orbit sums, invariances, edge cases" begin
        A = [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0]
        p = ParentLattice(A, [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        rs(cat, an) = Sites([Site([0.0, 0.0, 0.0], cat), Site([0.5, 0.5, 0.5], an)])
        sites = rs([0, 1, 2], [3])                         # Li⁺, Fe³⁺, vacancy | O²⁻
        q = [1, 3, 0, -2]
        run(s, cr, sel; kw...) = enumerate_structures(p, s; supercells = sel, concentration = cr,
                                     partition_threshold = 1_000_000, skip_resource_check = true, kw...)
        canon(e) = Set((e.supercells[s.supercell_id].hnf, s.labeling) for s in e)

        # Orbit sums: on one fixed cell with superperiodic structures kept, the orbit
        # sizes of the neutral representatives must add up to every neutral labeling
        # of that cell — n!/(a!b!c!) per neutral cation composition (O fills the anions).
        for n in 2:4, h in enumerate_hnfs(VolumeRange(n:n), p)
            e = run(sites, ConcentrationRange(4; charges = q), ExplicitHNFs([h]);
                    include_superperiodic = true)
            want = sum(factorial(n) ÷ (factorial(a) * factorial(b) * factorial(n - a - b))
                       for a in 0:n for b in 0:(n - a) if a + 3b == 2n; init = 0)
            @test sum(s.orbit_size for s in e; init = 0) == want
        end

        # Invariances: relabeling the cation species (charges carried along), scaling
        # every charge, or flipping every sign must give the same structures.
        for n in 1:4
            base = run(sites, ConcentrationRange(4; charges = q), VolumeRange(n:n))
            @test canon(run(sites, ConcentrationRange(4; charges = 3 .* q), VolumeRange(n:n))) == canon(base)
            @test canon(run(sites, ConcentrationRange(4; charges = -q), VolumeRange(n:n))) == canon(base)
            # Swap Li ↔ Fe (label 0 is now +3, label 1 is +1). Orbit representatives
            # can differ after relabeling, so compare counts supercell by supercell.
            swapped = run(sites, ConcentrationRange(4; charges = [3, 1, 0, -2]), VolumeRange(n:n))
            per_cell(e) = sort([(string(e.supercells[s.supercell_id].hnf.matrix), s.orbit_size) for s in e])
            @test per_cell(swapped) == per_cell(base)
        end

        # Charges that can never balance: nothing to enumerate, and no error.
        never = ConcentrationRange(4; charges = [1, 3, 1, 2])
        @test isempty(concentrations_in_range(never, 8))
        @test length(run(sites, never, VolumeRange(1:4))) == 0
        @test count_inequivalent(p, sites; supercells = VolumeRange(1:4), concentration = never) == 0

        # A label shared by both sublattices (vacancies on cation and anion sites —
        # Schottky-type): its one charge applies on either sublattice. Same set as
        # enumerating everything and keeping the neutral structures afterwards.
        sch = rs([0, 1, 2], [3, 2])
        neutral(s) = sum(q[l + 1] for l in s.labeling) == 0
        for n in 1:3
            f = run(sch, ConcentrationRange(4; charges = q), VolumeRange(n:n))
            u = run(sch, ConcentrationRange(4), VolumeRange(n:n))
            @test canon(f) == Set((u.supercells[s.supercell_id].hnf, s.labeling) for s in u if neutral(s))
            @test any(s -> any(==(2), s.labeling[n+1:end]), f)   # anion vacancies do occur
        end
    end

    # ---- multinomial_count, hash, unhash ----
    @testset "multinomial_count returns BigInt with correct values" begin
        @test multinomial_count([2, 2]) == 6
        @test multinomial_count([15, 17]) == BigInt(565722720)
        # Overflow case — Int64 would die at this size, BigInt handles it.
        n = 70
        c_big = multinomial_count([35, 35])
        @test c_big > BigInt(typemax(Int))
    end

    @testset "multinomial_hash bijection round-trip" begin
        # multinomial(4; 2, 2) = 6
        for idx in 0:5
            c = Enumlib.multinomial_unhash(idx, [2, 2])
            @test Enumlib.multinomial_hash(c, [2, 2]) == idx
        end

        # Larger: multinomial(6; 3, 2, 1) = 60
        for idx in 0:59
            c = Enumlib.multinomial_unhash(idx, [3, 2, 1])
            @test Enumlib.multinomial_hash(c, [3, 2, 1]) == idx
        end
    end

    @testset "Multinomial rank compatibility" begin
        # Zero-based positions 1 and 3 give 1 + 3. The next color is at
        # ordinal 1 in the two remaining slots, contributing another 6.
        for (mults, word) in (([2, 1, 1], Int8[2, 0, 1, 0]),
                              (Int32[2, 0, 1, 1], Int8[3, 0, 2, 0]))
            @test multinomial_hash(word, mults) == 10
            @test multinomial_unhash(10, mults) == word
        end

        # Exercise the largest complete Pascal row and larger sparse cases
        # where central coefficients would overflow but the ranks still fit.
        n = Sys.WORD_SIZE == 64 ? 66 : 33
        for mults in ([n ÷ 2, n - n ÷ 2], [2, 68], [68, 2], [0, 70, 0])
            last_id = Int(multinomial_count(mults) - 1)
            word = Int8[i - 1 for i in reverse(eachindex(mults)) for _ in 1:mults[i]]
            @test multinomial_hash(word, mults) == last_id
            @test multinomial_unhash(last_id, mults) == word
            @test multinomial_unhash(0, mults) == reverse(word)
        end
    end

    @testset "multinomial_hash range and consistency" begin
        # All hash values should fall in [0, C-1] and be distinct.
        mults = [3, 3]
        C = Int(multinomial_count(mults))
        seen = Set{Int}()
        for idx in 0:C-1
            c = Enumlib.multinomial_unhash(idx, mults)
            h = Enumlib.multinomial_hash(c, mults)
            @test 0 <= h < C
            push!(seen, h)
        end
        @test length(seen) == C
    end

    # ---- enumerate(...) at fixed concentration: locked reference counts ----
    @testset "FCC binary at fixed concentration — locked counts" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])

        # n=4 50% (2:2): 5 structures
        e = enumerate_structures(parent, sites; supercells = VolumeRange(4:4),
                                       concentration = concentration_count([2, 2]; n_total = 4))
        @test length(e) == 5

        # n=8 50% (4:4): 94
        e = enumerate_structures(parent, sites; supercells = VolumeRange(8:8),
                                       concentration = concentration_count([4, 4]; n_total = 8))
        @test length(e) == 94

        # n=8 3:5: 86
        e = enumerate_structures(parent, sites; supercells = VolumeRange(8:8),
                                       concentration = concentration_count([3, 5]; n_total = 8))
        @test length(e) == 86

        # n=12 50% (6:6): 1552
        e = enumerate_structures(parent, sites; supercells = VolumeRange(12:12),
                                       concentration = concentration_count([6, 6]; n_total = 12))
        @test length(e) == 1552
    end

    # ---- HF 2012 Table 1: per-HNF reference counts ----
    # v0.2-polish item from `docs/notes/v0.2-plan.md` line 443. The locked
    # totals above (5, 94, 86, 1552) are cumulative sums across all HNF orbits
    # at the given volume; a regression in the Pólya math or in how counts
    # split across HNFs can compensate within the sum and stay hidden. Locking
    # the per-HNF vectors catches that.
    #
    # The HNF ordering is the canonical order returned by `enumerate_hnfs` —
    # the same order `enumerate(...)` iterates them in. The per-HNF count
    # vectors below were computed against the v0.3.0 implementation and
    # cross-checked against the cumulative totals (which match HF 2012).
    @testset "FCC binary per-HNF counts (HF 2012 Table 1 anchors)" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])

        # n=4, 2:2 — 7 HNFs. Five SNF=[1,1,4] HNFs each contribute one
        # aperiodic 2:2 configuration; two SNF=[1,2,2] HNFs contribute zero
        # *aperiodic* configurations because all of their 2:2 layouts are
        # super-periodic (the order-2 element of the Z/2×Z/2 translation
        # subgroup fixes every 2:2 decoration on this cell). With
        # include_superperiodic = true the per-HNF vector becomes
        # [2, 2, 2, 2, 2, 2, 1] instead.
        hnfs4 = enumerate_hnfs(VolumeRange(4:4), parent)
        c_22 = concentration_count([2, 2]; n_total = 4)
        per_hnf_4 = [length(enumerate_structures(parent, sites;
                                       supercells = ExplicitHNFs([h]),
                                       concentration = c_22)) for h in hnfs4]
        @test per_hnf_4 == [1, 1, 1, 1, 1, 0, 0]
        @test sum(per_hnf_4) == 5

        # With super-periodics kept, every HNF carries 2:2 configurations.
        # The five SNF=[1,1,4] HNFs gain one super-periodic orbit each
        # (1 → 2); HNF #6 (SNF=[1,2,2], |G|=8) gains two (0 → 2); HNF #7
        # (SNF=[1,2,2], |G|=24) is the highly-symmetric supercell whose
        # larger stabilizer collapses what would be two orbits on HNF #6
        # into one (0 → 1).
        per_hnf_4_sp = [length(enumerate_structures(parent, sites;
                                          supercells = ExplicitHNFs([h]),
                                          concentration = c_22,
                                          include_superperiodic = true)) for h in hnfs4]
        @test per_hnf_4_sp == [2, 2, 2, 2, 2, 2, 1]

        # n=8, 4:4 — 20 HNFs. Mix of 6 / 4 / 5 / 3 / 2 per-HNF counts;
        # the distribution probes the stabilizer-and-translation-subgroup
        # machinery's behavior across HNF shapes.
        hnfs8 = enumerate_hnfs(VolumeRange(8:8), parent)
        c_44 = concentration_count([4, 4]; n_total = 8)
        per_hnf_8 = [length(enumerate_structures(parent, sites;
                                       supercells = ExplicitHNFs([h]),
                                       concentration = c_44)) for h in hnfs8]
        @test per_hnf_8 == [6, 6, 6, 4, 6, 4, 6, 6, 6, 6,
                            4, 4, 4, 5, 4, 4, 4, 3, 4, 2]
        @test sum(per_hnf_8) == 94
    end

    # ---- The identity test: sum of per-concentration enumerations == unrestricted ----
    # This is the load-bearing correctness check — proves the multinomial port
    # over the entire chunk-5 FCC corpus without needing to run the slow
    # Ag-Pt 32-cell test (5.7×10⁸ candidates).
    @testset "FCC binary identity: sum per concentration == unrestricted" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        for n in [4, 8, 12]
            unrestricted = length(enumerate_structures(parent, sites; supercells = VolumeRange(n:n)))
            total_per_c = 0
            for a in 1:n-1   # exclude monochromatic (super-periodic for n ≥ 2)
                c = concentration_count([a, n-a]; n_total = n)
                ce = enumerate_structures(parent, sites; supercells = VolumeRange(n:n), concentration = c)
                total_per_c += length(ce)
            end
            @test total_per_c == unrestricted
        end
    end

    @testset "FCC ternary identity at n=4 (locked: 96)" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1, 2])])
        unrestricted = length(enumerate_structures(parent, sites; supercells = VolumeRange(4:4)))
        @test unrestricted == 96
        total = 0
        for a in 0:4, b in 0:4-a
            c = 4 - a - b
            (a == 4 || b == 4 || c == 4) && continue
            conc = concentration_count([a, b, c]; n_total = 4)
            ce = enumerate_structures(parent, sites; supercells = VolumeRange(4:4), concentration = conc)
            total += length(ce)
        end
        @test total == 96
    end

    # ---- Dispatcher integration ----
    @testset ":auto picks :exhaustive without concentration, :multinomial with" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])

        # No concentration → :auto routes to :exhaustive
        e_auto = enumerate_structures(parent, sites; supercells = VolumeRange(4:4))
        e_exhaustive = enumerate_structures(parent, sites; supercells = VolumeRange(4:4), algorithm = :exhaustive)
        @test length(e_auto) == length(e_exhaustive)

        # With concentration → :auto routes to :multinomial
        c = concentration_count([2, 2]; n_total = 4)
        e_auto_c = enumerate_structures(parent, sites; supercells = VolumeRange(4:4), concentration = c)
        e_mult = enumerate_structures(parent, sites; supercells = VolumeRange(4:4),
                                            concentration = c, algorithm = :multinomial)
        @test length(e_auto_c) == length(e_mult)
    end

    @testset ":multinomial without concentration errors" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        @test_throws ArgumentError enumerate_structures(parent, sites; supercells = VolumeRange(4:4),
                                              algorithm = :multinomial)
    end

    # ---- ConcentrationRange dispatch ----
    @testset "ConcentrationRange loops over partitions" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        # Range covering all binary multiplicities at n=4: should equal unrestricted minus monochromatic.
        cr = ConcentrationRange([(1//4, 3//4), (1//4, 3//4)])  # excludes a=0 and a=4
        e = enumerate_structures(parent, sites; supercells = VolumeRange(4:4), concentration = cr)
        # Per-concentration: a=1 (1:3), a=2 (2:2), a=3 (3:1) = three Concentrations.
        # Each gives some count; sum should match the unrestricted minus monochromatic.
        unrestricted = length(enumerate_structures(parent, sites; supercells = VolumeRange(4:4)))
        @test length(e) == unrestricted   # all 19, since monochromatic dropped already
    end

    # ---- Partition-explosion gate ----
    @testset "Partition gate errors when partition_threshold exceeded" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        cr = ConcentrationRange([(0//1, 1//1), (0//1, 1//1)])
        # At n=4, this decomposes into 5 partitions — well below default 100.
        @test_nowarn enumerate_structures(parent, sites; supercells = VolumeRange(4:4), concentration = cr)

        # With a tight threshold, it errors.
        @test_throws PartitionExplosionError enumerate_structures(parent, sites;
            supercells = VolumeRange(4:4), concentration = cr, partition_threshold = 4)
    end

    @testset "Partition gate :ignore allows pass-through" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        cr = ConcentrationRange([(0//1, 1//1), (0//1, 1//1)])
        # 5 partitions at n=4, threshold 2, but :ignore lets it through.
        @test_nowarn enumerate_structures(parent, sites; supercells = VolumeRange(4:4),
                                                concentration = cr,
                                                partition_threshold = 2,
                                                on_partition_overflow = :ignore)
    end

    # ---- include_superperiodic at fixed concentration (chunk 6.2) ----
    # At asymmetric concentrations (3:5 in n=8), super-periodic structures are
    # number-theoretically empty: no period d|n with d<n admits a 3:5 split
    # (3 and 5 share no nontrivial factor with 8). So the kwarg is a no-op —
    # `=true` and `=false` must give the same count. Trip-wire for §5.2.1.
    @testset "include_superperiodic at asymmetric concentration is a no-op (trip-wire)" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
        c = concentration_count([3, 5]; n_total = 8)
        e_aper = enumerate_structures(parent, sites; supercells = VolumeRange(8:8), concentration = c)
        e_full = enumerate_structures(parent, sites; supercells = VolumeRange(8:8), concentration = c,
                                          include_superperiodic = true)
        @test length(e_aper) == length(e_full) == 86
    end

    # At symmetric concentrations (2:2 in n=4, 4:4 in n=8, 6:6 in n=12),
    # super-periodic structures exist: e.g., a period-4 4:4 cell tiled into
    # n=8 produces a 4:4 super-periodic structure at n=8. `=true` > `=false`.
    @testset "include_superperiodic at symmetric concentration (locked counts)" begin
        parent = ParentLattice([0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5])
        sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])

        # Aperiodic (chunk-6 locked): 5, 94, 1552.
        # Full Burnside captured at chunk-6.2 implementation: 13, 146, 1739.
        for (n, a, b, aper_ref, full_ref) in [(4, 2, 2, 5, 13),
                                              (8, 4, 4, 94, 146),
                                              (12, 6, 6, 1552, 1739)]
            c = concentration_count([a, b]; n_total = n)
            @test length(enumerate_structures(parent, sites; supercells = VolumeRange(n:n),
                                                  concentration = c)) == aper_ref
            @test length(enumerate_structures(parent, sites; supercells = VolumeRange(n:n),
                                                  concentration = c,
                                                  include_superperiodic = true)) == full_ref
        end
    end

end
