# Andrew Cakebread <acakebread@massivehadron.com> · https://github.com/acakebread/Permuradix
# From the repo root: julia --project=. bench/speedups/fcc/run.jl [--quick] [--all] [--no-open]
using Tar

const root = normpath(joinpath(@__DIR__, "../../.."))
const base = "9d4034229a8b18a6ef5835fa844e386297eb17a2"
const codec = "3cdb9f06388e05de28af44fd19d404aa36c1fab9"
const labels = ["Upstream", "Resource check", "Codec", "Both changes"]

function open_report(path)
    println("Report: ", path)
    "--no-open" in ARGS && return
    try
        run(Sys.iswindows() ? `rundll32.exe url.dll,FileProtocolHandler $path` :
            Sys.isapple() ? `open $path` : `xdg-open $path`; wait=false)
    catch
        @warn "Open the report path above in your browser."
    end
end

function run_demo()
    all(arg -> arg in ("--quick", "--all", "--no-open"), ARGS) ||
        error("Supported options are --quick, --all and --no-open")
    jobs = "--quick" in ARGS ? [3,5] : collect(1:8)
    rounds = "--quick" in ARGS ? 1 : 5
    variants = "--all" in ARGS ? 4 : 2
    for rev in (variants == 4 ? [base, codec] : [base])
        success(pipeline(`git -C $root cat-file -e $rev`, stderr=devnull)) ||
            error("Missing local Git revision $rev. See bench/speedups/fcc/README.md.")
    end
    # Only the report folder persists. No server, network requests or checkout changes.
    out = mktempdir(; prefix="enumlib-fcc-", cleanup=false)
    page = joinpath(out, "index.html")
    template = read(joinpath(@__DIR__, "index.html"), String)
    samples = [[Float64[] for _ in 1:8] for _ in 1:variants]
    verified = 0
    function publish(variant, status)
        array(values) = "[" * join(values, ",") * "]"
        series = join((array(array.(rows)) for rows in samples), ",")
        data = """{"jobs":$jobs,"rounds":$rounds,"verified":$verified,"variant":$variant,
                   "status":"$status","julia":"$VERSION","samples":[$series]}"""
        # A classic script works over file://. Embed the final data for offline sharing.
        tmp = joinpath(out, "next.js")
        write(tmp, "update($data);")
        mv(tmp, joinpath(out, "state.js"); force=true)
        if !isfile(page) || status != "running"
            write(page, replace(template, "const initial = null;" => "const initial = $data;"))
        end
    end
    active = 1
    publish(active, "running")
    open_report(page)
    try
        for variant in 1:variants
            active = variant
            publish(active, "running")
            println(labels[variant], " · compiling and warming up")
            mktempdir() do dir
                # Take the complete base or #6 source and apply just the two
                # resource-check source files from this checkout for variants 2 and 4.
                rev = variant <= 2 ? base : codec
                Tar.extract(`git -C $root archive $rev src`, dir)
                if iseven(variant)
                    for file in ("src/algorithms/polya.jl", "src/enumerate.jl")
                        cp(joinpath(root, file), joinpath(dir, file); force=true)
                    end
                end
                worker = joinpath(@__DIR__, "worker.jl")
                cmd = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$root $worker $dir $rounds $jobs`
                open(cmd, "r") do io
                    for round in 0:rounds, job in jobs
                        row = split(readline(io))
                        length(row) == 3 && parse(Int, row[1]) == round && parse(Int, row[2]) == job ||
                            error("Worker stopped or returned unexpected data at case $job")
                        if round > 0
                            push!(samples[variant][job], parse(Float64, row[3]))
                        end
                        verified += 1
                        publish(active, "running")
                    end
                end
            end
            totals = sum(samples[variant][jobs])
            ms = sort(totals)[(rounds + 1) ÷ 2]
            println(labels[variant], " · ", round(ms, digits=3), " ms · verified")
        end
        publish(active, "complete")
        println("Finished. Save or share ", page)
    catch
        publish(active, "failed")
        rethrow()
    end
end

run_demo()
