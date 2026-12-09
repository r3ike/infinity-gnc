using StaticArrays

mutable struct IntegratorConing
    beta::SVector{3, Float64}               # angle accumulated
    last_delta_alpha::SVector{3, Float64}
end

function IntegratorConing()
    
end


function integrate!(fn::IntegratorConing, val::SVector{3, Float64}, dt::Float64)
    
end

function reset!(fn::IntegratorConing)
    
end

