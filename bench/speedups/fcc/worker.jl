# Private worker for run.jl. Each source tree gets a fresh Julia process.
include(joinpath(abspath(ARGS[1]), "src", "Enumlib.jl"))
using .Enumlib

# Species, volume, expected structure count and ordered FNV-1a checksum at 9d40342.
const cases = [
    (2, 4, 5, 0xa3020b694f4931d2),
    (2, 8, 94, 0xb5b5635f3611f6c9),
    (2, 12, 1552, 0x5f7262b490706b39),
    (2, 14, 3610, 0xce483cd8c2112981),
    (2, 16, 18425, 0x255f9a652898211a),
    (2, 18, 75498, 0x1c9f48419ff84c5e),
    (3, 9, 1061, 0x043240cc06dd0a87),
    (3, 12, 47126, 0xd5403d9fa5140531),
]

function signature(result)
    mix(h, x) = (h ⊻ UInt64(x)) * UInt64(1099511628211)
    h = UInt64(14695981039346656037)
    for s in result
        h = mix(mix(h, s.supercell_id), s.orbit_size)
        for x in s.labeling
            h = mix(h, x)
        end
    end
    return length(result), h
end

function measure(jobs, rounds)
    fcc = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0])
    inputs = [(Sites(fcc, collect(0:k-1)), VolumeRange(n:n), Concentration(fill(1//k, k)))
              for (k, n, _, _) in cases[jobs]]
    solve((sites, cells, conc)) = enumerate_structures(fcc, sites; supercells=cells, concentration=conc)
    for round in 0:rounds, (i, job) in enumerate(jobs)
        _, _, count, checksum = cases[job]
        input = inputs[i]
        start = time_ns()
        result = solve(input)
        ms = (time_ns() - start) / 1e6
        signature(result) == (count, checksum) || error("Output mismatch on FCC case $job")
        # Report only verified results. Round zero warms up all methods.
        println(round, " ", job, " ", ms)
        flush(stdout)
    end
end

measure(parse.(Int, ARGS[3:end]), parse(Int, ARGS[2]))
