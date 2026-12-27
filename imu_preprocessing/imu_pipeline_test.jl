include("utils/plot_utils.jl")

include("imu_samples_gen.jl")
include("NotchFilter2nd.jl")
include("ButterworthLPF2nd.jl")

include("ImuCalibrator.jl")
include("IntegratorConing.jl")

using LinearAlgebra

Base.@kwdef struct PipelineConfig
    fs::Float64          = 1000.0
    notch_freq::Float64  = 120.0
    notch_param::Float64 = 5.0    # bw o Q, in base alla firma del tuo costruttore
    lpf_cutoff::Float64  = 50.0
end

function run_pipeline(data)
    
end

function main()
    cfg  = PipelineConfig()
    # Init sequence
    
    data = gen_imu_6dof_samples()

    #-------------------------------------------------
    #           Calibrazione
    #-------------------------------------------------

    calibrator = ImuCalibrator()
    runCalib!(calibrator)

    a_calibrated = zeros(3, length(data.t))
    for i in 1:length(data.t)
        a_calibrated[:, i], _= apply!(calibrator, SVector{3}(data.a_raw[:, i]), SVector{3}(data.w_raw[:, i]))
    end

    #-------------------------------------------------
    #           FILTRAGGIO
    #-------------------------------------------------
    acc_notch = zeros(length(data.t))

    # --------- NOTCH FILTER
    notch = NotchFilter2nd(cfg.fs, cfg.notch_freq, cfg.notch_param)
    for i in 1:length(data.t)
        acc_notch[i] = update!(notch, a_calibrated[1, i])
    end

    acc_lpf = zeros(length(data.t))
    # ---------- LPF FILTER
    lpf = ButterworthLPF2nd(cfg.fs, cfg.lpf_cutoff)
    for i in 1:length(data.t)
        acc_lpf[i] = update!(lpf, acc_notch[i])
    end


    a_true_x = data.a_true[1, :]
    a_raw_x  = data.a_raw[1, :]

    p_raw,   p_fft_raw   = plot_stage(data.t, a_raw_x,   a_true_x, cfg.fs, "Raw (before calib & notch)"; ylims=(-3, 3), sig_label="raw")
    p_notch, p_fft_notch = plot_stage(data.t, acc_notch, a_true_x, cfg.fs, "After Calib + Notch")
    p_lpf,   p_fft_lpf   = plot_stage(data.t, acc_lpf,   a_true_x, cfg.fs, "After Calib + Notch + LPF")

    plt_tot = plot(p_raw, p_fft_raw, p_notch, p_fft_notch, p_lpf, p_fft_lpf;
        layout = (3, 2),
        size   = (1000, 1000),
        dpi    = 300,
    )

    out_path = joinpath("result", "preprocessing_pipeline.svg")
    mkpath(dirname(out_path))
    savefig(plt_tot, "./result/preprocessing_pipeline.svg")
end

main()