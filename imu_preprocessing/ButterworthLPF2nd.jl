using StaticArrays

mutable struct ButterworthLPF2nd
    b0::Float64
    b1::Float64
    b2::Float64
    a1::Float64
    a2::Float64

    x1::SVector{3, Float64}
    x2::SVector{3, Float64}
    y1::SVector{3, Float64}
    y2::SVector{3, Float64}
end

function ButterworthLPF2nd(fs::Real, fc::Real)
    K = tan((pi * fc) / fs)
    K2 = K * K
    C = 1 + sqrt(2.0) * K + K2

    b0 = K2 / C
    b1 = 2 * b0
    b2 = b0
    a1 = 2 * (K2 - 1) / C
    a2 = (1 - sqrt(2.0) * K + K2) / C

    zero_vec = zeros(SVector{3, Float64})

    return ButterworthLPF2nd(b0, b1, b2, a1, a2, zero_vec, zero_vec, zero_vec, zero_vec)
end

function update!(f::ButterworthLPF2nd, x::SVector{3, Float64})
    y = (f.b0 * x) + (f.b1 * f.x1) + (f.b2 * f.x2) - (f.a1 * f.y1) - (f.a2 * f.y2)

    f.x2 = f.x1
    f.x1 = x
    f.y2 = f.y1
    f.y1 = y

    return y
end


function reset!(f::ButterworthLPF2nd)
    f.x1 = f.x2 = f.y1 = f.y2 = 0.0
end

