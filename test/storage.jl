using Serialization

@testset "Portable container" begin
    mktempdir() do dir
        c = Config(; resolution=12, thermal_diffusion=0.1, boundary_cooling=0.1, segregation=0.1)
        s = initialize_volume(c)
        path = save_snapshot(joinpath(dir, snapshot_name(3)), s)
        @test basename(path) == "state_00000003.pgs"
        @test snapshot_files(dir) == [path]
        t = load_snapshot(path)
        @test t.temperature == s.temperature && t.metal == s.metal
        @test t.mask == s.mask && t.radius == s.radius && t.iteration == s.iteration

        # Any flipped byte is detected by the checksum.
        bytes = read(path)
        bytes[end ÷ 2] ⊻= 0x01
        write(joinpath(dir, "bad.pgs"), bytes)
        @test_throws PlanetGenesis.StorageError load_snapshot(joinpath(dir, "bad.pgs"))
        write(joinpath(dir, "short.pgs"), bytes[1:(end - 9)])
        @test_throws PlanetGenesis.StorageError load_snapshot(joinpath(dir, "short.pgs"))

        # Kinds are not interchangeable.
        cp = save_checkpoint(joinpath(dir, "cp.pgs"), s, c)
        @test_throws PlanetGenesis.StorageError load_snapshot(cp)
        @test_throws PlanetGenesis.StorageError load_checkpoint(path)

        # Legacy files are refused unless explicitly trusted.
        legacy = joinpath(dir, "old", "state_00000003.jls")
        mkpath(dirname(legacy))
        open(legacy, "w") do io
            serialize(
                io,
                (
                    schema=1,
                    iteration=s.iteration,
                    temperature=s.temperature,
                    metal=s.metal,
                    mask=s.mask,
                    radius=s.radius,
                ),
            )
        end
        @test_throws PlanetGenesis.StorageError load_snapshot(legacy)
        @test_throws PlanetGenesis.StorageError snapshot_files(dirname(legacy))
        @test_throws ArgumentError migrate_legacy(legacy, joinpath(dir, "new.pgs"))
        m = load_snapshot(migrate_legacy(legacy, joinpath(dir, "new.pgs"); trusted=true))
        @test m.temperature == s.temperature && m.metal == s.metal

        # The disc prototype uses the same container.
        p = initialize(Config(; resolution=16))
        q = load_snapshot(save_snapshot(joinpath(dir, "disc.pgs"), p))
        @test q isa PlanetState && q.temperature == p.temperature && q.mask == p.mask
    end
end
