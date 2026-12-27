using StaticArrays

mutable struct Integrator
    reset_dt::Float64                               # dt after which te integrator is ready
    integrated_dt::Float64                           # total dt integrated
    integrated_value::SVector{3, Float64}           # integrated value 
    last_val::SVector{3, Float64} 

end

function Integrator(reset_dt)
    
    return Integrator(reset_dt, 0.0, zeros(SVector{3, Float64}), zeros(SVector{3, Float64}))
end

function integrate!(fn::Integrator, val::SVector{3, Float64}, dt::Float64)
    fn.integrated_dt += dt

    delta_val = 0.5 * (val + fn.last_val) * dt

    fn.integrated_value += delta_val

    fn.last_val = val
    return delta_val
end

function ready(fn::Integrator)
    return (fn.integrated_dt >= fn.reset_dt)
end

function reset!(fn::Integrator)
    fn.last_val = zeros(SVector{3, Float64})
    fn.integrated_dt = 0.0
    fn.integrated_value = zeros(SVector{3, Float64})
end


function test_integrator()
    integrator = Integrator(1)

    delta1 = integrate!(integrator,  SVector(0.0, 0.0, 0.0), 0.5)
    println(delta1)
    delta2 = integrate!(integrator,  SVector(1.0, 1.0, 1.0), 0.5)

    if ready(integrator)
        println(integrator.integrated_value)
        println(integrator.integrated_dt)
    end
end

#test_integrator()