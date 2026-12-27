include("Integrator.jl")
using StaticArrays
using LinearAlgebra

mutable struct IntegratorConing
    beta::SVector{3, Float64}               # accumulated coning correction
    last_alpha::SVector{3, Float64}
    last_delta_alpha::SVector{3, Float64}
    integrator::Integrator
end

function IntegratorConing(reset_dt)
    integrator = Integrator(reset_dt)

    return IntegratorConing(zeros(SVector{3, Float64}), zeros(SVector{3, Float64}), zeros(SVector{3, Float64}), integrator)
end


function integrate!(fn::IntegratorConing, val::SVector{3, Float64}, dt::Float64)
    delta_alpha = integrate!(fn.integrator, val, dt)
    
    fn.beta +=   cross((1/2 * (fn.last_alpha + 1/6 * fn.last_delta_alpha)), delta_alpha)

    fn.last_delta_alpha = delta_alpha
    fn.last_alpha = fn.integrator.integrated_value
end

function applyCorrections!(fn::IntegratorConing)
    fn.integrator.integrated_value += fn.beta
    corrected_value = fn.integrator.integrated_value
    reset!(fn)

    return corrected_value
end

function ready(fn::IntegratorConing)
    return ready(fn.integrator)
end

function reset!(fn::IntegratorConing)
    reset!(fn.integrator)
    fn.beta = zeros(SVector{3, Float64})
    fn.last_alpha = zeros(SVector{3, Float64})
    fn.last_delta_alpha = zeros(SVector{3, Float64})
end

