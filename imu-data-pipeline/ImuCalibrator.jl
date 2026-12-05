using StaticArrays

# B: Vector that contains the Zero-g offeset of the gyroscope
# S: Diag matrix that contains the scale factors of the gyroscope
mutable struct GyroCalibParameters
    B::SVector{3, Float64}
    S::SMatrix{3,3, Float64}
end

# B: Vector that contains the Zero-g offeset of the accelerometer
# S: Diag matrix that contains the scale factors of the accelerometer
# M: Cross-Axis Sensitivity matrix, fix the misalignment of the axis
mutable struct AccCalibParameters
    B::SVector{3, Float64}
    S::SMatrix{3,3, Float64}
    M::SMatrix{3,3, Float64}
end

mutable struct ImuCalibrator
    steps::Int
end

#s teps: number of steps of the calibration
function ImuCalibrator(steps::Int=1000)
    
    return ImuCalibrator(steps)
end

function run!(f::ImuCalibrator, acc_data::Matrix{Float64}, gyro_data::Matrix{Float64})
    #Check dimensions
    @assert size(M, 1) == 3 "The matrix needs to have 3 rows"
    @assert size(M, 2) >= x "The matrix needs to have unleast $x columns"

    for i in 1:f.steps
        
    end

    return AccCalibParameters(), GyroCalibParameters()
end