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