using Plots
using FFTW

const SPECTRUM_STYLE = (
    xlabel = "Frequenza (Hz)",
    ylabel = "Ampiezza",
    lw     = 1.5,
    color  = :blue,
    legend = false,
    grid   = true,
)

function compute_spectrum(signal::AbstractVector, fs::Real)
    n = length(signal)
    F = rfft(signal)
    freqs = rfftfreq(n, fs)
    amp = abs.(F) .* (2.0 / n)
    amp[1] /= 2.0                  # DC (0 Hz)
    iseven(n) && (amp[end] /= 2.0) # Nyquist
    return freqs, amp
end

function plot_stage(t, sig, ref, fs, title; ylims=(-1.5, 1.5), sig_label="filtered")
    p_time = plot(t, ref; title=title, label="true", ylims=ylims)
    plot!(p_time, t, sig; label=sig_label)

    freqs, amp = compute_spectrum(sig, fs)
    p_fft = plot(freqs, amp;
        title = "FFT — $title",
        xlims = (0, fs / 2),
        SPECTRUM_STYLE...,
    )
    return p_time, p_fft
end


function plot_imu_debug(cfg, data, imu_lpf_filtered, imu_integrated;
                        acc_axis::Int = 1, gyro_axis::Int = 4,
                        savepath::Union{Nothing,String} = nothing)

    # ---- assi temporali ----
    t_raw = data.t                                    # già a fs_raw
    N_int = size(imu_integrated, 2)
    # l'integrato k-esimo copre la finestra ((k-1)/exit_freq, k/exit_freq]
    t_int = (1:N_int) ./ cfg.exit_freq

    # ================= ACC =================
    p_acc = plot(t_raw, imu_lpf_filtered[acc_axis, :],
                 label       = "LPF acc (asse $acc_axis)",
                 xlabel      = "tempo [s]",
                 ylabel      = "acc [m/s²]",
                 lw          = 1,
                 color       = :blue,
                 legend      = :topleft,
                 title       = "Accelerometro — asse $acc_axis",
                 titlefont   = 11)

    p_acc = twinx(p_acc)                             # secondo asse Y
    plot!(p_acc, t_int, imu_integrated[acc_axis, :],
          label  = "integrato acc (Δv)",
          ylabel = "Δv [m/s]",
          lw     = 1.5,
          color  = :red)

    # ================= GYRO =================
    gyro_idx = gyro_axis - 3
    p_gyro = plot(t_raw, imu_lpf_filtered[gyro_axis, :],
                  label      = "LPF gyro (asse $gyro_idx)",
                  xlabel     = "tempo [s]",
                  ylabel     = "ω [rad/s]",
                  lw         = 1,
                  color      = :blue,
                  legend     = :topleft,
                  title      = "Giroscopio — asse $gyro_idx",
                  titlefont  = 11)

    p_gyro = twinx(p_gyro)
    plot!(p_gyro, t_int, imu_integrated[gyro_axis, :],
          label  = "integrato gyro (Δθ)",
          ylabel = "Δθ [rad]",
          lw     = 1.5,
          color  = :red)

    # ---- layout ----
    p = plot(p_acc, p_gyro,
             layout = (2, 1),
             size   = (1000, 700),
             link   = :x)                            # stesso asse X

    savepath !== nothing && savefig(p, savepath)
    return p
end