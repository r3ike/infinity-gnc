using StaticArrays
using LinearAlgebra

# B: Vector that contains the Zero-g offeset of the gyroscope
# S: Diag matrix that contains the scale factors of the gyroscope
struct GyroCalibParameters
    B::SVector{3, Float64}
    S::SMatrix{3,3, Float64, 9}
end

# B: Vector that contains the Zero-g offeset of the accelerometer
# S: Diag matrix that contains the scale factors of the accelerometer
# M: Cross-Axis Sensitivity matrix, fix the misalignment of the axis
struct AccCalibParameters
    B::SVector{3, Float64}
    S::SMatrix{3,3, Float64, 9}
    M::SMatrix{3,3, Float64, 9}
end

mutable struct ImuCalibrator
    steps::Int
    acc_cal_params::AccCalibParameters
    gyro_cal_params::GyroCalibParameters
end

#s teps: number of steps of the calibration
function ImuCalibrator(steps::Int=1000)
    zero_vec = zeros(SVector{3, Float64})
    id_mat = SMatrix{3, 3, Float64, 9}(I)

    accParams = AccCalibParameters(zero_vec, id_mat, id_mat)
    gyroParams = GyroCalibParameters(zero_vec, id_mat)
    return ImuCalibrator(steps, accParams , gyroParams)
end

# function runCalib!(fn::ImuCalibrator, acc_data::Matrix{Float64}, gyro_data::Matrix{Float64})
function runCalib!(fn::ImuCalibrator)
    #Check dimensions
    #@assert size(acc_data, 1) == 3 "acc_data needs to have 3 rows"
    #@assert size(gyro_data, 1) == 3 "gyro_data needs to have 3 rows"
    #@assert size(acc_data, 2) >= f.steps "acc_data needs to have at least $(f.steps) columns"
    #@assert size(gyro_data, 2) == size(acc_data, 2) "acc_data and gyro_data must have the same number of columns"

    # calibration logic
    fn.acc_cal_params = AccCalibParameters([0.15, -0.20, 0.30], SMatrix{3, 3, Float64, 9}(I), SMatrix{3, 3, Float64, 9}(I))
    fn.gyro_cal_params = GyroCalibParameters(deg2rad.([0.8, -1.2, 0.5]), SMatrix{3, 3, Float64, 9}(I))
end


function apply!(fn::ImuCalibrator, acc_sample::SVector{3, Float64}, gyro_sample::SVector{3, Float64})
    return ((acc_sample - fn.acc_cal_params.B), (gyro_sample - fn.gyro_cal_params.B))
end


function testImuCalibrator()
    calibrator = ImuCalibrator(1000)
    runCalib!(calibrator)
    calibrated_data = apply!(calibrator, SVector(1.0, 1.0, 1.0), SVector(1.0, 1.0, 1.0))

    println(calibrated_data)
end

#testImuCalibrator()