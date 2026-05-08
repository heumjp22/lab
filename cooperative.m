clear;
clc;

FFT_Size = 256;
GI_Size = FFT_Size / 4;
Modulation_Order = 4;
Data_Size = FFT_Size * Modulation_Order;
Multi_Path = 7;
SNR = 0 : 3 : 30;
Iteration = 10000;

SISO_BER = zeros(1,length(SNR));
AF_BER = zeros(1,length(SNR));
DF_BER = zeros(1,length(SNR));

for i = 1 : length(SNR)

    SISO_error = 0;
    AF_error = 0;
    DF_error = 0;

    N0 = 10^(-SNR(i)/10);

    for j = 1 : Iteration

        bit_data = randi([0 1], 1, Data_Size);
        modulation_data = base_mod(bit_data, Modulation_Order);

        ifft_data = sqrt(FFT_Size) * ifft(modulation_data, FFT_Size);

        CP = ifft_data(FFT_Size - GI_Size + 1 : FFT_Size);
        CP_ifft_data = [CP, ifft_data];

        h_sd = Rayleigh_channel(Multi_Path);
        h_sr = Rayleigh_channel(Multi_Path);
        h_rd = Rayleigh_channel(Multi_Path);

        H_sd = fft(h_sd, FFT_Size);
        H_sr = fft(h_sr, FFT_Size);
        H_rd = fft(h_rd, FFT_Size);

        % ================= SISO =================
        ch_SISO = conv(CP_ifft_data, h_sd);
        rx_SISO = awgn_noise(ch_SISO, SNR(i));

        remove_CP_SISO = rx_SISO(GI_Size + 1 : GI_Size + FFT_Size);
        FFT_SISO = (1/sqrt(FFT_Size)) * fft(remove_CP_SISO, FFT_Size);

        EQ_SISO = FFT_SISO ./ H_sd;
        data_SISO = base_demod(EQ_SISO, Modulation_Order);

        SISO_error = SISO_error + sum(bit_data ~= data_SISO);

        % ================= AF =================
        ch_AF1 = conv(CP_ifft_data, h_sr);
        rx_AF1 = awgn_noise(ch_AF1, SNR(i));

        beta_r = sqrt(1/(norm(h_sr)^2 + N0));
        tx_AF_relay = rx_AF1 * beta_r;

        ch_AF2 = conv(tx_AF_relay, h_rd);
        rx_AF2 = awgn_noise(ch_AF2, SNR(i));

        remove_CP_AF = rx_AF2(GI_Size + 1 : GI_Size + FFT_Size);
        FFT_AF = (1/sqrt(FFT_Size)) * fft(remove_CP_AF, FFT_Size);

        H_AF = beta_r .* H_sr .* H_rd;

        a1 = conj(H_sd) ./ N0;
        
        a2 = sqrt(1./(abs(H_sr).^2 + N0 )).*conj(H_sr).*conj(H_rd)./(((abs(H_rd).^2 ./ (abs(H_sr).^2 + N0)) + 1).*N0);

        AF_combined = (a1 .* FFT_SISO + a2 .* FFT_AF) ./ (a1 .* H_sd + a2 .* H_AF);

        data_AF = base_demod(AF_combined, Modulation_Order);

        AF_error = AF_error + sum(bit_data ~= data_AF);

        % ================= DF =================
        ch_DF1 = conv(CP_ifft_data, h_sr);
        rx_DF1 = awgn_noise(ch_DF1, SNR(i));

        remove_CP_DF1 = rx_DF1(GI_Size + 1 : GI_Size + FFT_Size);
        FFT_DF1 = (1/sqrt(FFT_Size)) * fft(remove_CP_DF1, FFT_Size);

        EQ_DF1 = FFT_DF1 ./ H_sr;
        data_DF1 = base_demod(EQ_DF1, Modulation_Order);

        modulation_DF_data = base_mod(data_DF1, Modulation_Order);
    
        ifft_DF_data = sqrt(FFT_Size) * ifft(modulation_DF_data, FFT_Size);

        CP_DF = ifft_DF_data(FFT_Size - GI_Size + 1 : FFT_Size);
        CP_ifft_DF_data = [CP_DF, ifft_DF_data];

        ch_DF2 = conv(CP_ifft_DF_data, h_rd);
        rx_DF2 = awgn_noise(ch_DF2, SNR(i));

        remove_CP_DF2 = rx_DF2(GI_Size + 1 : GI_Size + FFT_Size);
        FFT_DF2 = (1/sqrt(FFT_Size)) * fft(remove_CP_DF2, FFT_Size);

        b1 = conj(H_sd) ./ N0;
        b2 = conj(H_rd) ./ N0;

        DF_combined = (b1 .* FFT_SISO + b2 .* FFT_DF2) ./ (b1 .* H_sd + b2 .* H_rd);

        data_DF = base_demod(DF_combined, Modulation_Order);

        DF_error = DF_error + sum(bit_data ~= data_DF);

    end

    SISO_BER(i) = SISO_error / (Data_Size * Iteration);
    AF_BER(i) = AF_error / (Data_Size * Iteration);
    DF_BER(i) = DF_error / (Data_Size * Iteration);

end

semilogy(SNR, SISO_BER, '-o');
hold on
semilogy(SNR, AF_BER, '-o');
semilogy(SNR, DF_BER, '-o');

xlim([0 30]);
ylim([1e-6 1]);
ylabel('BER');
xlabel('SNR');
legend('SISO','AF','DF');
title('AF-DF based on OFDM system의 BER 그래프');
grid on;