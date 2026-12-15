# Convert legacy Julia-serialized results (.jls) under a folder to the
# portable .pgs format. The originals are kept. Run only on folders created
# by this project on this machine: reading .jls files can execute code.
#
#   julia --project=. examples/migrate_snapshots.jl simulations/esfera
using PlanetGenesis

function migrate_tree(root)
    converted = 0
    for (dir, _, files) in walkdir(root)
        for f in files
            endswith(f, ".jls") || continue
            source = joinpath(dir, f)
            target = source[1:(end - 4)] * ".pgs"
            isfile(target) && continue
            migrate_legacy(source, target; trusted=true)
            converted += 1
        end
    end
    println("Converted files: ", converted)
end

length(ARGS) == 1 || error("usage: migrate_snapshots.jl <folder>")
migrate_tree(only(ARGS))
