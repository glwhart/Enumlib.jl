# Phase 9 — Fortran-compatible struct_enum.in reader + struct_enum.out writer
# (the drop-in enum.x I/O). Pure Julia — no external binaries. The Fortran/pymatgen
# cross-checks (needing a built enum.x + a pymatgen venv) live in
# test/integration/phase9/.
#
# Reference counts are harvested from the existing suite's Fortran-anchored corpora
# (test_enumerate.jl, test_concentration.jl) so this file re-uses the same locked
# numbers rather than inventing new ones.

using Test
using Enumlib

# Build a current-format struct_enum.in string for a case.
function _sen(; A, dset, labels, nmin, nmax, conc)
    io = IOBuffer()
    println(io, "case"); println(io, "bulk")
    for j in 1:3; println(io, join(A[:, j], " ")); end
    println(io, maximum(maximum.(labels)) + 1, " -nary case")
    println(io, length(dset), " # nD")
    for (p, l) in zip(dset, labels)
        println(io, join(A * p, " "), "  ", join(l, "/"))
    end
    println(io, nmin, " ", nmax); println(io, "1e-6"); println(io, "full")
    conc === nothing || for (lo, hi, den) in conc; println(io, lo, " ", hi, " ", den); end
    return String(take!(io))
end

_readsen(s) = Enumlib.read_struct_enum_in(IOBuffer(s))
_count(inp) = length(enumerate_structures(inp.parent, inp.sites; supercells = inp.selection,
                     concentration = inp.concentration,
                     partition_threshold = 1_000_000, skip_resource_check = true))

# The counting-only path behind `bin/polya.jl` (the Fortran polya.x's job): the
# Pólya/Burnside count must equal the number of structures enum.x actually writes.
_polya(inp) = count_inequivalent(inp.parent, inp.sites; supercells = inp.selection,
                     concentration = inp.concentration)

const FCC  = [0.5 0.5 0.0; 0.5 0.0 0.5; 0.0 0.5 0.5]     # test_enumerate / test_concentration
const FCC2 = [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0]     # test_enumerate regime-C / diamond
const SC   = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
const HCP  = (a = 1.0; c = sqrt(8/3); [a -a/2 0.0; 0.0 a*sqrt(3)/2 0.0; 0.0 0.0 c])

@testset "struct_enum I/O (Phase 9 drop-in)" begin

    @testset "reader → enumerate / Pólya count parity (suite corpora)" begin
        # (name, A, dset, labels, [(nmin, nmax, conc, ref) ...])
        cases = [
            ("fcc binary", FCC, [[0.0,0,0]], [[0,1]], [
                (4,4,nothing,19), (8,8,nothing,390),
                (4,4,[(2,2,4),(2,2,4)],5), (8,8,[(4,4,8),(4,4,8)],94), (8,8,[(3,3,8),(5,5,8)],86)]),
            ("fcc ternary", FCC, [[0.0,0,0]], [[0,1,2]], [(4,4,nothing,96)]),
            ("hcp binary", HCP, [[0.0,0,0],[1/3,2/3,1/2]], [[0,1],[0,1]],
                [(n,n,nothing,[3,10,50,270,651,4793][n]) for n in 1:6]),
            ("diamond", FCC2, [[0.0,0,0],[0.25,0.25,0.25]], [[0,1],[0,1]],
                [(n,n,nothing,[3,7,33,171][n]) for n in 1:4]),
            ("zinc-blende", FCC2, [[0.0,0,0],[0.25,0.25,0.25]], [[0,1],[2,3]],
                [(n,n,nothing,[4,11,52,290][n]) for n in 1:4]),
            ("half-Heusler", FCC2, [[0.0,0,0],[0.25,0.25,0.25],[0.75,0.75,0.75]], [[0,1],[2],[2]],
                [(n,n,nothing,[2,2,6,19,28][n]) for n in 1:5]),
            # full-Heusler with Y = Z = {2} used to be here (Fortran 3, 7, 30, 156). That
            # labeled cell is twice its primitive cell, so those counts include smaller-cell
            # structures again; it is now rejected (see the testset after this loop).
            ("perovskite", SC, [[0.0,0,0],[0.5,0.5,0.5],[0.5,0.5,0.0],[0.5,0.0,0.5],[0.0,0.5,0.5]],
                [[0,1],[2,3],[4],[4],[4]], [(n,n,nothing,[4,15,48,301][n]) for n in 1:4]),
            # Multilattice AND multinary (>2 species) — closes the coverage gap probed
            # 2026-08. Both are head-to-head-verified against the Fortran enum.x.
            #   • hcp ternary: uniform multilattice (Regime B) with a genuinely ternary
            #     sublattice — the prime "multilattice + multinary" case.
            #   • diamond [0,1,2,3]&[4,5]: heterogeneous (Regime C) with DISJOINT label
            #     sets, one quaternary sublattice. (Overlapping label sets across
            #     symmetry-equivalent sublattices deliberately diverge from Fortran —
            #     see phase9-design.md §9d — so that case is intentionally NOT asserted here.)
            ("hcp ternary", HCP, [[0.0,0,0],[1/3,2/3,1/2]], [[0,1,2],[0,1,2]],
                [(n,n,nothing,[6,51,450,5568][n]) for n in 1:4]),
            ("diamond quaternary+binary (disjoint)", FCC2, [[0.0,0,0],[0.25,0.25,0.25]],
                [[0,1,2,3],[4,5]], [(1,1,nothing,8),(2,2,nothing,50)]),
        ]
        for (name, A, dset, labels, rows) in cases
            @testset "$name" begin
                for (nmin, nmax, conc, ref) in rows
                    inp = _readsen(_sen(; A, dset, labels, nmin, nmax, conc))
                    @test _count(inp) == ref
                    @test _polya(inp) == ref     # bin/polya.jl path
                end
            end
        end
        @testset "full-Heusler with Y = Z rejected (cell not primitive)" begin
            inp = _readsen(_sen(; A = FCC2,
                                dset = [[0.0,0,0],[0.25,0.25,0.25],[0.5,0.5,0.5],[0.75,0.75,0.75]],
                                labels = [[2],[0,1],[2],[0,1]], nmin = 1, nmax = 1, conc = nothing))
            @test_throws ArgumentError _count(inp)
        end
    end

    @testset "writer well-formedness (27-token rows, labeling length, RunTot)" begin
        for (A, dset, labels, n) in [
                (FCC,  [[0.0,0,0]],                   [[0,1]],       4),
                (HCP,  [[0.0,0,0],[1/3,2/3,1/2]],     [[0,1],[0,1]], 3),
                (FCC2, [[0.0,0,0],[0.25,0.25,0.25]],  [[0,1],[2,3]], 2)]
            inp = _readsen(_sen(; A, dset, labels, nmin = n, nmax = n, conc = nothing))
            e = enumerate_structures(inp.parent, inp.sites; supercells = inp.selection,
                          concentration = inp.concentration,
                          partition_threshold = 1_000_000, skip_resource_check = true)
            fbuf = IOBuffer(); sbuf = IOBuffer()
            Enumlib.write_struct_enum_out(fbuf, e; input = inp, stdout_io = sbuf)
            lines = split(strip(String(take!(fbuf))), '\n')
            hdr = findfirst(l -> startswith(l, "start   #tot"), lines)
            @test hdr !== nothing
            @test any(l -> occursin("full list of labelings", l), lines)
            data = lines[hdr+1:end]
            @test length(data) == length(e)                       # one row per structure
            nD = length(dset)
            for row in data
                toks = split(row)
                @test length(toks) == 27                          # 27-token makeStr contract
                @test length(last(toks)) == n * nD                # labeling length = n·nD
                @test all(c -> c in '0':'9', last(toks))          # labeling is digits
            end
            # stdout RunTot table: final data row's last token == structure count
            trows = [split(l) for l in split(strip(String(take!(sbuf))), '\n') if occursin(r"^\s*\d", l)]
            @test parse(Int, last(last(trows))) == length(e)
        end
    end

    @testset "reader warns when d-vectors look fractional" begin
        # Rocksalt with the lattice in Å (a = 4.2). Written correctly, the second
        # d-vector is Cartesian (2.1, 2.1, 2.1). The classic mistake writes the
        # POSCAR's Direct coordinates (0.5, 0.5, 0.5) instead — the same text that is
        # *correct* when the lattice is given in units of a, so only the lattice
        # scale tells them apart.
        A_ang = 4.2 * FCC2
        sen(A, cart) = _sen(; A, dset = [zeros(3), A \ cart], labels = [[0, 1], [2]],
                            nmin = 1, nmax = 2, conc = nothing)
        mistake = sen(A_ang, [0.5, 0.5, 0.5])
        @test_logs (:warn, r"look like fractional") match_mode = :any (try
            _readsen(mistake)
        catch
        end)
        @test_nowarn _readsen(sen(A_ang, [2.1, 2.1, 2.1]))     # correct, in Å
        @test_nowarn _readsen(sen(FCC2, [0.5, 0.5, 0.5]))      # correct, in units of a
        # One site at the origin is in [0, 1] under any convention — no warning.
        @test_nowarn _readsen(_sen(; A = A_ang, dset = [zeros(3)], labels = [[0, 1]],
                                   nmin = 1, nmax = 2, conc = nothing))
    end

    @testset "enum.x enumerates every composition in range, with no partition limit" begin
        # Rocksalt carbide: five metals share the cation site, carbon alone on the
        # anion site, n = 4. Without a concentration block the reader synthesizes
        # the full range — 1287 compositions of 8 sites, over the API's default
        # partition limit of 100 — and a block spanning [0, 1] for every species is
        # the same range given explicitly. The Fortran enum.x enumerates both, and a
        # CLI user cannot raise the limit, so enum.x must not apply it. The count is
        # the fcc five-species count at n = 4, since the carbon site is fixed.
        carbide(conc) = _sen(; A = FCC, dset = [zeros(3), FCC \ [0.5, 0.5, 0.5]],
                             labels = [[0, 1, 2, 3, 4], [5]], nmin = 4, nmax = 4, conc)
        fcc5 = count_inequivalent(ParentLattice(FCC),
                   Sites([Site([0.0, 0.0, 0.0], [0, 1, 2, 3, 4])]); supercells = VolumeRange(4:4))
        @test fcc5 == 675
        saved = copy(Base.ARGS)
        try
            for conc in (nothing, [(0, 1, 1) for _ in 1:6])
                mktempdir() do dir
                    cd(dir) do
                        write("struct_enum.in", carbide(conc))
                        empty!(Base.ARGS)
                        @test redirect_stdout(devnull) do; Enumlib.enum_main(); end == 0
                        rows = split(read("struct_enum.out", String), '\n')
                        hdr = findfirst(l -> startswith(l, "start   #tot"), rows)
                        data = filter(!isempty, rows[hdr+1:end])
                        @test length(data) == fcc5
                        @test all(r -> parse(Int, split(r)[4]) > 0, data)   # labdegn never 0
                    end
                end
            end
        finally
            append!(empty!(Base.ARGS), saved)
        end
    end

    @testset "writer: charges annotate the Type lines without adding lines" begin
        # makeStr locates data rows by header line count, so a charged range must
        # leave the line count alone; the charges ride along as trailing comments.
        inp = _readsen(_sen(; A = FCC2, dset = [[0.0,0,0],[0.25,0.25,0.25]],
                            labels = [[0,1],[2,3]], nmin = 2, nmax = 2, conc = nothing))
        inp_q = merge(inp, (concentration = ConcentrationRange(4; charges = [1, 2, -1, -2]),))
        out = map((inp, inp_q)) do x
            e = enumerate_structures(x.parent, x.sites; supercells = x.selection,
                          concentration = x.concentration,
                          partition_threshold = 1_000_000, skip_resource_check = true)
            fbuf = IOBuffer()
            Enumlib.write_struct_enum_out(fbuf, e; input = x, stdout_io = IOBuffer())
            (split(String(take!(fbuf)), '\n'), e)
        end
        (lines, e), (lines_q, e_q) = out
        hdr(ls) = findfirst(l -> startswith(l, "start   #tot"), ls)
        @test hdr(lines) == hdr(lines_q)
        @test !any(l -> occursin("# charge", l), lines)
        @test count(l -> occursin(r"^Type \d+:.*# charge", l), lines_q) == 4
        @test length(lines_q) - hdr(lines_q) == length(e_q) + 1   # data rows + trailing ""
        @test 0 < length(e_q) < length(e)
    end

    @testset "makestr.x — struct_enum.out → vasp.* POSCARs" begin
        # Full CLI path: enum.x writes struct_enum.out, makestr.x reads it back and
        # writes POSCARs. Pins the two contracts pymatgen's EnumlibAdaptor depends
        # on — `vasp.<n>` naming, and the Fortran 0-based range convention it calls
        # makestr.x with (`struct_enum.out 0 N-1`).
        saved = copy(Base.ARGS)
        try
            mktempdir() do dir
                cd(dir) do
                    write("struct_enum.in",
                          _sen(; A = FCC, dset = [[0.0,0,0]], labels = [[0,1]],
                                 nmin = 1, nmax = 2, conc = nothing))

                    empty!(Base.ARGS)
                    @test Enumlib.enum_main() == 0
                    @test isfile("struct_enum.out")

                    out = Enumlib.read_struct_enum_out("struct_enum.out")
                    @test out.nD == 1
                    @test out.k == 2
                    @test !isempty(out.structures)
                    nstruct = length(out.structures)

                    # Labelings survive the write→read round trip intact.
                    e = enumerate_structures(_readsen(read("struct_enum.in", String)).parent,
                                  _readsen(read("struct_enum.in", String)).sites;
                                  supercells = VolumeRange(1:2))
                    @test [collect(Int.(to_labeling(s))) for s in e.structures] ==
                          [collect(Int.(s.labeling)) for s in out.structures]

                    # 0-based range, exactly as pymatgen invokes the Fortran binary.
                    empty!(Base.ARGS)
                    append!(Base.ARGS, ["struct_enum.out", "0", string(nstruct - 1)])
                    @test Enumlib.makestr_main() == 0
                    for n in 1:nstruct
                        @test isfile("vasp.$n")
                    end
                    @test length(filter(f -> startswith(f, "vasp."), readdir())) == nstruct

                    # Each POSCAR is byte-identical to what to_poscar produces
                    # directly from the enumeration — one geometry path, not two.
                    syms = ["A", "B"]
                    for (strN, s) in Base.enumerate(e.structures)
                        io = IOBuffer()
                        to_poscar(io, s, e.parent, e.supercells[s.supercell_id].hnf;
                                  super_periodic = false, species_symbols = syms,
                                  enumlib_id = strN)
                        @test strip(String(take!(io))) == strip(read("vasp.$strN", String))
                    end

                    # A single number selects one structure; out-of-range fails loudly.
                    rm.(filter(f -> startswith(f, "vasp."), readdir()))
                    empty!(Base.ARGS); append!(Base.ARGS, ["struct_enum.out", "1"])
                    @test Enumlib.makestr_main() == 0
                    @test readdir() |> fs -> count(startswith("vasp."), fs) == 1

                    empty!(Base.ARGS)
                    append!(Base.ARGS, ["struct_enum.out", string(nstruct + 50)])
                    @test Enumlib.makestr_main() == 1
                end
            end
        finally
            empty!(Base.ARGS); append!(Base.ARGS, saved)
        end
    end

    @testset "enum.x accepts a non-primitive parent with a warning" begin
        # The Julia functions reject a non-primitive parent (test_primitive_check.jl),
        # but enum.x enumerates it with a warning, as the Fortran enum.x did, because
        # pymatgen's EnumlibAdaptor writes its supercells to struct_enum.in as given.
        # Case 1: fcc entered as a 4-site cube lists 5 structures at volume 1
        # (CHANGELOG). Case 2, GitHub issue #4: pymatgen's doping test, a 1x2x3
        # LiFePO4 supercell with 23 Fe and 1 Ca on 24 Fe sites, run through enum.x and
        # makestr.x as pymatgen runs them. Before Spacey 0.9.2 enum.x failed here with
        # "No dset match" (96 operations found instead of 48).
        cube = _sen(; A = SC, dset = [[0.0,0,0],[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0]],
                    labels = [[0,1] for _ in 1:4], nmin = 1, nmax = 1, conc = nothing)
        issue4 = read(joinpath(@__DIR__, "data", "issue4_struct_enum.in"), String)
        saved = copy(Base.ARGS)
        try
            for (input, nexpected) in ((cube, 5), (issue4, 1))
                mktempdir() do dir
                    cd(dir) do
                        write("struct_enum.in", input)
                        empty!(Base.ARGS)
                        rc = @test_logs (:warn, r"not primitive") redirect_stdout(devnull) do
                            Enumlib.enum_main()
                        end
                        @test rc == 0
                        out = Enumlib.read_struct_enum_out("struct_enum.out")
                        @test length(out.structures) == nexpected
                        append!(empty!(Base.ARGS), ["struct_enum.out", "0", string(nexpected - 1)])
                        @test Enumlib.makestr_main() == 0
                        @test count(startswith("vasp."), readdir()) == nexpected
                    end
                end
            end
        finally
            append!(empty!(Base.ARGS), saved)
        end
    end

    @testset "CLI positional input file (Fortran driver contract)" begin
        # driver.f90 / driver_polya.f90: arg 1 is an optional input filename
        # defaulting to struct_enum.in, arg 2 a legacy algorithm switch we ignore.
        # conda-forge's enumlib feedstock tests with `enum.x struct_enum.in.fcc`,
        # so dropping the filename argument would fail that package's own test.
        @test Enumlib._cli_input_file("enum.x", String[]) == "struct_enum.in"
        @test Enumlib._cli_input_file("enum.x", ["mine.in"]) == "mine.in"
        @test Enumlib._cli_input_file("polya.x", ["struct_enum.in.fcc"]) == "struct_enum.in.fcc"
        # Flags are not filenames, whichever side of the positional they sit on.
        @test Enumlib._cli_input_file("polya.x",
                                      ["--include-superperiodic", "x.in"]) == "x.in"
        @test Enumlib._cli_input_file("enum.x", ["-V"]) == "struct_enum.in"
        # The legacy second positional is accepted, warned about, and ignored.
        @test (@test_logs (:warn, r"origCrossOutAlgorithm") Enumlib._cli_input_file(
            "enum.x", ["a.in", "F"])) == "a.in"
    end

    @testset "reader rejects out-of-scope inputs (clear errors, not wrong answers)" begin
        base(; kw...) = _sen(; A = FCC, dset = [[0.0,0,0]], labels = [[0,1]],
                             nmin = 1, nmax = 2, conc = nothing, kw...)
        @test_throws ArgumentError _readsen(replace(base(), "bulk" => "surf"))   # 2D deferred
        @test_throws ArgumentError _readsen(replace(base(), "full" => "part"))   # part unsupported
        # ...and the message tells the user what to change.
        msg = try _readsen(replace(base(), "full" => "part")); "" catch err; sprint(showerror, err) end
        @test occursin("full list of labelings", msg) && occursin("AAAB", msg)
        @test_throws ArgumentError _readsen(replace(base(), "0/1" => "0/1/5"))   # label ≥ k marker
    end
end
