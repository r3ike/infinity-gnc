include("utils/plot_utils.jl")

include("imu_samples_gen.jl")
include("NotchFilter2nd.jl")
include("ButterworthLPF2nd.jl")

include("ImuCalibrator.jl")
include("IntegratorConing.jl")

using LinearAlgebra

Base.@kwdef struct PipelineConfig
    t::Float64 = 10.0 # durata simulazione
    fs::Float64 = 2000.0
    exit_freq::Float64 = 400.0
    acc_notch_freq::Float64  = 120.0
    gyro_notch_freq::Float64  = 120.0
    acc_notch_param::Float64 = 5.0    # bw o Q, in base alla firma del tuo costruttore
    gyro_notch_param::Float64 = 5.0    # bw o Q, in base alla firma del tuo costruttore
    acc_lpf_cutoff::Float64  = 50.0
    gyro_lpf_cutoff::Float64  = 50.0
end

function run_pipeline(cfg, data)
    calibrator = ImuCalibrator()
    runCalib!(calibrator)

    acc_notch = NotchFilter2nd(cfg.fs, cfg.acc_notch_freq, cfg.acc_notch_param)
    gyro_notch = NotchFilter2nd(cfg.fs, cfg.gyro_notch_freq, cfg.gyro_notch_param)

    acc_lpf = ButterworthLPF2nd(cfg.fs, cfg.acc_lpf_cutoff)
    gyro_lpf = ButterworthLPF2nd(cfg.fs, cfg.gyro_lpf_cutoff)

    gyro_integrator = IntegratorConing(1.0/cfg.exit_freq)
    acc_integrator = Integrator(1.0/cfg.exit_freq)

    # da 1 a 3 acc mentre da 4 a 6 gyro
    imu_samples_calibrated = zeros(6, length(data.t))
    imu_samples_lpf_filtered = zeros(6, length(data.t))
    imu_samples_notch_filtered = zeros(6, length(data.t))

    imu_samples_integrated = zeros(6, Int(cfg.exit_freq * cfg.t))
    n_acc = n_gyro = 1   # numero valore sottocampionati

    for i in 1:length(data.t)
        # Calibration
        imu_samples_calibrated[1:3, i], imu_samples_calibrated[4:6, i] = apply!(calibrator, SVector{3}(data.a_raw[:, i]), SVector{3}(data.w_raw[:, i]))

        # Temperature compensation

        # Filters
        imu_samples_notch_filtered[1:3, i] = update!(acc_notch, SVector{3}(imu_samples_calibrated[1:3, i]))
        imu_samples_notch_filtered[4:6, i] = update!(gyro_notch, SVector{3}(imu_samples_calibrated[4:6, i]))

        imu_samples_lpf_filtered[1:3, i] = update!(acc_lpf, SVector{3}(imu_samples_notch_filtered[1:3, i]))
        imu_samples_lpf_filtered[4:6, i] = update!(gyro_lpf, SVector{3}(imu_samples_notch_filtered[4:6, i]))

        # Integration
        integrate!(acc_integrator, SVector{3}(imu_samples_lpf_filtered[1:3, i]), 1.0/cfg.fs)
        integrate!(gyro_integrator, SVector{3}(imu_samples_lpf_filtered[4:6, i]), 1.0/cfg.fs)

        if ready(acc_integrator)
            # copia valore nel buffer e fare reset
            imu_samples_integrated[1:3, n_acc] = acc_integrator.integrated_value
            reset!(acc_integrator)
            n_acc += 1
        end

        if ready(gyro_integrator)
            # copia valore nel buffer e fare reset
            imu_samples_integrated[4:6, n_gyro] = applyCorrections!(gyro_integrator)
            n_gyro += 1
        end
    end

    return imu_samples_calibrated, imu_samples_notch_filtered, imu_samples_lpf_filtered, imu_samples_integrated
end

function main()
    cfg  = PipelineConfig()
    # Init sequence
    
    data = gen_imu_6dof_samples(cfg.t, cfg.fs)

    imu_calibrated, imu_notch_filtered, imu_lpf_filtered, imu_integrated = run_pipeline(cfg, data)

    a_true_x = data.a_true[1, :]
    a_raw_x  = data.a_raw[1, :]

    p_raw,   p_fft_raw   = plot_stage(data.t, a_raw_x,   a_true_x, cfg.fs, "Raw (before calib & notch)"; ylims=(-3, 3), sig_label="raw")
    p_notch, p_fft_notch = plot_stage(data.t, imu_notch_filtered[1, :], a_true_x, cfg.fs, "After Calib + Notch")
    p_lpf,   p_fft_lpf   = plot_stage(data.t, imu_lpf_filtered[1, :],   a_true_x, cfg.fs, "After Calib + Notch + LPF")

    plt_tot = plot(p_raw, p_fft_raw, p_notch, p_fft_notch, p_lpf, p_fft_lpf;
        layout = (3, 2),
        size   = (1000, 1000),
        dpi    = 300,
    )

    out_path = joinpath("result", "pipeline_signals_analisys.svg")
    mkpath(dirname(out_path))

    plot_imu_debug(cfg, data, imu_lpf_filtered, imu_integrated, savepath = "result/imu_pipeline_dbg.svg")

    savefig(plt_tot, "./result/preprocessing_pipeline.svg")
end

main()