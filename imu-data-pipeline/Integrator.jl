using StaticArrays

mutable struct Integrator
    reset_dt::Float64                               # dt after which te integrator is ready
    integrated_dt::Float64                           # total dt integrated
    integrated_value::SVector{3, Float64}           # integrated value 
    last_val::Float64

end

function Integrator(reset_dt)
    
    return Integrator(reset_dt, 0.0, 0.0, 0.0)
end

function integrate!(fn::Integrator, val::SVector{3, Float64}, dt::Float64)
    fn.integrated_dt += dt

    delta_val = 0.5 * (val + fn.last_val) * dt

    fn.integrated_value += delta_val

    fn.last_val = val
    return delta_val
end

function reset!(fn::Integrator)
    
end