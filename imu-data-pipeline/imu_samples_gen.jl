using Random
using LinearAlgebra

function gen_imu_6dof_samples(durata_s = 5.0, fs_raw = 1000.0)
    dt = 1.0 / fs_raw
    t = 0.0:dt:durata_s
    N = length(t)

    # Real acc data
    a_true = zeros(3, N)
    a_true[1, :] = @. 0.8 * sin(2π * 0.5 * t)
    a_true[2, :] = @. 0.3 * sin(2π * 0.5 * t)
    a_true[3, :] = @. 9.81 + 2.0 * sin(2π * 1.0 * t)

    w_true = zeros(3, N)
    w_true[1, :] = @. deg2rad(15.0) * sin(2π * 1.0 * t) # Roll rate
    w_true[2, :] = @. deg2rad(8.0)  * cos(2π * 1.0 * t) # Pitch rate
    w_true[3, :] = @. deg2rad(3.0)  * sin(2π * 0.1 * t) # Yaw rate

    # ---------------------------------------------------------------
    # 2. VIBRAZIONI STRUTTURALI (MOTORE a 120 Hz / 7200 RPM)
    # ---------------------------------------------------------------
    f_vib = 120.0
    v_acc = zeros(3, N)
    v_gyro = zeros(3, N)
    
    # Ampiezze delle vibrazioni
    A_acc = [1.5, 1.2, 2.5]                           # m/s²
    A_gyro = deg2rad.([3.0, 2.5, 1.0])                 # rad/s

    for i in 1:N
        v_acc[:, i]  = A_acc .* sin(2π * f_vib * t[i])
        v_gyro[:, i] = A_gyro .* sin(2π * f_vib * t[i])
    end
    # ---------------------------------------------------------------
    # 3. IMPERFEZIONI DEI SENSORI (Bias, Drift, Rumore)
    # ---------------------------------------------------------------
    # Bias statico iniziale
    b_acc_static  = [0.15, -0.20, 0.30]               # m/s²
    b_gyro_static = deg2rad.([0.8, -1.2, 0.5])        # rad/s

    # Random Walk (Drift del bias nel tempo)
    sigma_drift_acc  = 0.002                          # Drift accelerometro
    sigma_drift_gyro = deg2rad(0.01)                  # Drift giroscopio (ARW/Inaccuracy)
    
    b_acc_drift  = cumsum(sigma_drift_acc .* sqrt(dt) .* randn(3, N), dims=2)
    b_gyro_drift = cumsum(sigma_drift_gyro .* sqrt(dt) .* randn(3, N), dims=2)

    # Rumore bianco di misura (White Gaussian Noise)
    sigma_noise_acc  = 0.08                           # m/s²
    sigma_noise_gyro = deg2rad(0.15)                  # rad/s

    noise_acc  = sigma_noise_acc .* randn(3, N)
    noise_gyro = sigma_noise_gyro .* randn(3, N)

    # ---------------------------------------------------------------
    # 4. COMPOSIZIONE SEGNALI GREZZI (RAW MEASUREMENTS)
    # ---------------------------------------------------------------
    a_raw = a_true .+ v_acc .+ b_acc_static .+ b_acc_drift .+ noise_acc
    w_raw = w_true .+ v_gyro .+ b_gyro_static .+ b_gyro_drift .+ noise_gyro

    return (
        t = t,
        a_raw = a_raw,    # Accelerometro grezzo (3xN)
        w_raw = w_raw,    # Giroscopio grezzo (3xN)
        a_true = a_true,  # Accelerazione vera (3xN)
        w_true = w_true,  # Velocità angolare vera (3xN)
        f_vib = f_vib,
        b_acc_total = b_acc_static .+ b_acc_drift,
        b_gyro_total = b_gyro_static .+ b_gyro_drift
    )
end

