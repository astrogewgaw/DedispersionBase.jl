"""
    acctype(T)

Type that samples of eltype `T` are summed in, and that the output has: `Int32`
for 8-bit input, `Int64` for other integers and the input's own type for floats.
"""
acctype(::Type{UInt8}) = Int32
acctype(::Type{Int8}) = Int32
acctype(::Type{Bool}) = Int32
acctype(::Type{<:Integer}) = Int64
acctype(::Type{T}) where {T <: AbstractFloat} = T
acctype(::Type{<:Real}) = Float64
