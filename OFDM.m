clear;
clc;

FFT_Size = 256;
GI_Size = FFT_Size / 4;
Modulation_Order = 4;
Data_Size = FFT_Size * Modulation_Order;
Multi_Path = 7;
SNR = 0 : 3 : 30;
Iteration = 10000;

for i = 1 : length(SNR)
    error = 0;

    for j = 1 : Iteration
        bit_data = randi([0 1], 1, Data_Size);

        modulation_data = base_mod(bit_data, Modulation_Order);

        ifft_data = sqrt(FFT_Size) * ifft(modulation_data, FFT_Size);

        CP = ifft_data(FFT_Size - GI_Size + 1 : FFT_Size);
        CP_ifft_data = [CP, ifft_data];

        h = Rayleigh_channel(Multi_Path);

        ch = conv(CP_ifft_data, h);

        send_data = awgn_noise(ch, SNR(i));

        remove_CP = send_data(GI_Size + 1 : GI_Size + FFT_Size);

        FFT_Data = (1/sqrt(FFT_Size)) * fft(remove_CP, FFT_Size);

        H = fft(h, FFT_Size);

        Equalize_data = FFT_Data ./ H;

        data = base_demod(Equalize_data, Modulation_Order);

        error = error + sum(bit_data ~= data);
    end

    BER(i) = error / (Data_Size * Iteration);
end

semilogy(SNR, BER, '-o');
ylim([1e-3 1]);
ylabel('BER');
xlabel('SNR (dB)');
title('BER Performance');
grid on;