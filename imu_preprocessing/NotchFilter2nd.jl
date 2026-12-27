using StaticArrays

mutable struct NotchFilter2nd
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

function NotchFilter2nd(fs::Real, f0::Real, Q::Real)
    w0 = (2*pi * f0) / fs
    alpha = sin(w0) / 2 * Q
    C = 1 + alpha

    b0 = 1 / C
    b1 = (-2 * cos(w0)) / C
    b2 = b0
    a1 = b1
    a2 = (1 - alpha) / C

    zero_vec = zeros(SVector{3, Float64})

    return NotchFilter2nd(b0, b1, b2, a1, a2, zero_vec, zero_vec, zero_vec, zero_vec)
end

function reset!(f::NotchFilter2nd)
    f.x1 = f.x2 = f.y1 = f.y2 = 0.0
end

function update!(f::NotchFilter2nd, x::SVector{3, Float64})
    y = f.b0 * (x + f.x2) + (f.b1 * f.x1) - (f.b1 * f.y1) - (f.a2 * f.y2)
    
    f.x2 = f.x1
    f.x1 = x
    f.y2 = f.y1
    f.y1 = y
    return y
end