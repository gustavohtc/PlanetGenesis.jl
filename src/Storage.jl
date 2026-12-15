# Portable, self-describing container for snapshots and checkpoints.
#
# Layout (all integers little-endian):
#   8 bytes   magic "PGENESIS"
#   UInt32    container version (STORAGE_VERSION)
#   UInt64    header length in bytes
#   header    UTF-8 TOML: metadata plus an ordered list of arrays
#   arrays    raw column-major data, in header order
#   UInt32    CRC32c of every preceding byte
#
# Reading never executes code from the file, unlike Serialization. Metadata
# floats are printed in shortest round-trip form, so values are exact.

const STORAGE_MAGIC = b"PGENESIS"
const STORAGE_VERSION = UInt32(1)
const STORAGE_TYPES = Dict("Float64" => Float64, "UInt8" => UInt8)

"Raised when a file is not a valid PlanetGenesis container."
struct StorageError <: Exception
    msg::String
end
Base.showerror(io::IO, e::StorageError) = print(io, "StorageError: ", e.msg)

function check_endianness()
    ENDIAN_BOM == 0x04030201 || throw(StorageError("only little-endian hosts are supported"))
end

stored_array(a::BitArray) = UInt8.(a)
stored_array(a::Array{Float64}) = a
stored_array(a::Array{UInt8}) = a
stored_array(a) = throw(ArgumentError("unsupported array type $(typeof(a))"))

"""
    write_container(path, meta, arrays)

Write `meta` (a TOML-compatible Dict) and the named `arrays`
(a vector of `name => Array`) atomically to `path`.
"""
function write_container(path::AbstractString, meta::AbstractDict, arrays)
    check_endianness()
    header = Dict{String,Any}(meta)
    header["format"] = "PlanetGenesis container"
    header["package_version"] = string(pkgversion(@__MODULE__))
    header["arrays"] = map(arrays) do (name, a)
        b = stored_array(a)
        Dict(
            "name" => string(name),
            "type" => string(eltype(b)),
            "dims" => collect(size(b)),
            "bytes" => sizeof(b),
        )
    end
    text = sprint(TOML.print, header)
    isempty(dirname(path)) || mkpath(dirname(path))
    tmp = path * ".tmp"
    open(tmp, "w") do io
        write(io, STORAGE_MAGIC, STORAGE_VERSION, UInt64(sizeof(text)), text)
        for (_, a) in arrays
            write(io, stored_array(a))
        end
    end
    crc = open(io -> crc32c(io), tmp)
    open(io -> write(io, crc), tmp, "a")
    mv(tmp, path; force=true)
    return path
end

"Return true when `path` starts with the container magic bytes."
function is_container(path::AbstractString)
    isfile(path) && filesize(path) >= length(STORAGE_MAGIC) || return false
    open(io -> read(io, length(STORAGE_MAGIC)) == STORAGE_MAGIC, path)
end

"""
    read_container(path) -> (meta, arrays)

Validate the checksum and return the TOML header and a `Dict` of arrays.
"""
function read_container(path::AbstractString)
    check_endianness()
    if !is_container(path)
        hint = if endswith(path, ".jls")
            " Legacy Julia-serialized files must be converted with migrate_legacy " *
            "(see examples/migrate_snapshots.jl), and only if you trust their origin."
        else
            ""
        end
        throw(StorageError("$path is not a PlanetGenesis container.$hint"))
    end
    total = filesize(path)
    open(path) do io
        expected = crc32c(io, total - 4)
        read(io, UInt32) == expected || throw(StorageError("checksum mismatch in $path"))
        seek(io, length(STORAGE_MAGIC))
        version = read(io, UInt32)
        version == STORAGE_VERSION || throw(StorageError("unsupported container version $version"))
        n = read(io, UInt64)
        n <= total || throw(StorageError("corrupt header length"))
        meta = TOML.parse(String(read(io, n)))
        arrays = Dict{String,Array}()
        for spec in meta["arrays"]
            T = get(STORAGE_TYPES, spec["type"], nothing)
            T === nothing && throw(StorageError("unsupported array type $(spec["type"])"))
            dims = Tuple(Int.(spec["dims"]))
            all(>=(0), dims) && prod(dims) * sizeof(T) == spec["bytes"] ||
                throw(StorageError("inconsistent array $(spec["name"])"))
            position(io) + spec["bytes"] <= total - 4 ||
                throw(StorageError("truncated array $(spec["name"])"))
            arrays[spec["name"]] = read!(io, Array{T}(undef, dims))
        end
        position(io) == total - 4 || throw(StorageError("trailing data in $path"))
        return meta, arrays
    end
end

# Flat structs of numbers become TOML tables; `nothing` fields are omitted.
function struct_table(x)
    Dict{String,Any}(
        string(k) => getfield(x, k) for k in fieldnames(typeof(x)) if getfield(x, k) !== nothing
    )
end
keywords(t::AbstractDict) = (Symbol(k) => v for (k, v) in t)
