include("imu_samples_gen.jl")
include("NotchFilter2nd.jl")
include("ButterworthLPF2nd.jl")

include("ImuCalibrator.jl")
include("IntegratorConing.jl")

using LinearAlgebra
using Plots
using FFTW

default(dpi=300, size=(1000, 1000))


function main()
    # Init sequence
    
    data = gen_imu_6dof_samples()

    plt_acc_raw = plot(data.t, data.a_true[1, :], title="Before notch", label = "true", ylims=(-3, 3))
    plot!(plt_acc_raw, data.t, data.a_raw[1, :], label="raw")


    F = rfft(data.a_raw[1, :])
    freqs = rfftfreq(length(data.t), 1000.0)          # Genera il vettore delle frequenze in Hz [0, fs/2]

    # 4. Normalizzazione dell'ampiezza
    # Scalatura per il numero di campioni N (moltiplicato per 2 per la trasformata a lato singolo)
    ampiezza = abs.(F) .* (2.0 / length(data.t))

    # 5. Generazione del grafico dello spettro
    plt_fft_raw = plot(freqs, ampiezza,
        xlabel = "Frequenza (Hz)",
        ylabel = "Ampiezza",
        title = "FFT before Notch",
        xlims = (0, 1000 / 2),         # Limite massimo alla frequenza di Nyquist (500 Hz)
        lw = 1.5,
        color = :blue,
        legend = false,
        grid = true)

    #-------------------------------------------------
    #           Calibrazione
    #-------------------------------------------------

    calibrator = ImuCalibrator()
    runCalib!(calibrator)

    a_x_calibrated = zeros(3, length(data.t))
    for i in 1:length(data.t)
        a_x_calibrated[:, i] = apply!(calibrator, data.a_raw[:, i])
    end

    #-------------------------------------------------
    #           FILTRAGGIO
    #-------------------------------------------------
    a_x_filtered = zeros(length(data.t))


    # --------- NOTCH FILTER
    notch = NotchFilter2nd(1000.0, 120.0, 5.0)
    for i in 1:length(data.t)
        a_x_filtered[i] = update!(notch, a_x_calibrated[1, i])
    end

    plt_acc_filtered_notch = plot(data.t, data.a_true[1, :],title= "After Notch" ,label="true", ylims=(-1.5, 1.5))
    plot!(plt_acc_filtered_notch, data.t, a_x_filtered, label="filtered")

    F = rfft(a_x_filtered)
    freqs = rfftfreq(length(data.t), 1000.0)          # Genera il vettore delle frequenze in Hz [0, fs/2]

    # 4. Normalizzazione dell'ampiezza
    # Scalatura per il numero di campioni N (moltiplicato per 2 per la trasformata a lato singolo)
    ampiezza = abs.(F) .* (2.0 / length(data.t))

    # 5. Generazione del grafico dello spettro
    plt_fft_filtered_notch = plot(freqs, ampiezza,
        xlabel = "Frequenza (Hz)",
        ylabel = "Ampiezza",
        title = "FFT after notch",
        xlims = (0, 1000 / 2),         # Limite massimo alla frequenza di Nyquist (500 Hz)
        lw = 1.5,
        color = :blue,
        legend = false,
        grid = true)



    # ---------- LPF FILTER
    lpf = ButterworthLPF2nd(1000, 50)
    for i in 1:length(data.t)
        a_x_filtered[i] = update!(lpf, a_x_filtered[i])
    end

    plt_acc_filtered = plot(data.t, data.a_true[1, :],title= "After Notch + LPF" ,label="true", ylims=(-1.5, 1.5))
    plot!(plt_acc_filtered, data.t, a_x_filtered, label="filtered")

    F = rfft(a_x_filtered)
    freqs = rfftfreq(length(data.t), 1000.0)          # Genera il vettore delle frequenze in Hz [0, fs/2]

    # 4. Normalizzazione dell'ampiezza
    # Scalatura per il numero di campioni N (moltiplicato per 2 per la trasformata a lato singolo)
    ampiezza = abs.(F) .* (2.0 / length(data.t))

    # 5. Generazione del grafico dello spettro
    plt_fft_filtered = plot(freqs, ampiezza,
        xlabel = "Frequenza (Hz)",
        ylabel = "Ampiezza",
        title = "FFT after notch + LPF",
        xlims = (0, 1000 / 2),         # Limite massimo alla frequenza di Nyquist (500 Hz)
        lw = 1.5,
        color = :blue,
        legend = false,
        grid = true)


    plt_acc_tot = plot(plt_acc_raw, plt_fft_raw, plt_acc_filtered_notch, plt_fft_filtered_notch,plt_acc_filtered, plt_fft_filtered,layout=(3,2))

    savefig(plt_acc_tot, "./result/preprocessing_pipeline.svg")
end

main()