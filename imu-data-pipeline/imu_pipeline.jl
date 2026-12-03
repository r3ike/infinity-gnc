include("imu_samples_gen.jl")
using LinearAlgebra
using Plots

function lpf_calc_coeff(sample_rate, cutoff_freq)
    return (

    )
end

# Biquad Butterworth 2nd Order
function lpf_update()
    
end


function main()
    # Init sequence
    lpf_coef = lpf_calc_coeff(1000, 50)

    data = gen_imu_6dof_samples()

end

main()