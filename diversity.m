clear;
clc;

FFT_Size = 128;
GI_Size = FFT_Size / 4;
Modulation_Order = 4;
Data_Size = FFT_Size * Modulation_Order;
Multi_Path = 7;
SNR = 0 : 3 : 30;
Iteration = 10000;

SISO_BER = zeros(1,length(SNR));
SC_BER =  zeros(1,length(SNR));
EGC_BER = zeros(1,length(SNR));
MRC_BER = zeros(1,length(SNR));
STBC_BER = zeros(1,length(SNR));

for i = 1 : length(SNR)
    SISO_error = 0;
    SC_error = 0;
    EGC_error = 0;
    MRC_error = 0;
    STBC_error = 0;
    
    for a = 1 : Iteration   

        bit_data = randi([0 1],1,Data_Size);
        modulation_data = base_mod(bit_data, Modulation_Order);
        ifft_data =  sqrt(FFT_Size) * ifft(modulation_data, FFT_Size);
        CP =  ifft_data(FFT_Size - GI_Size + 1 : FFT_Size);
        CP_ifft_data = [CP,ifft_data];
        
        
        h1 = Rayleigh_channel(Multi_Path);
        H1 = fft(h1,FFT_Size);
        ch1 = conv(CP_ifft_data,h1);
        rx_ch1 = awgn_noise(ch1,SNR(i));
        remove_CP_ch1 = rx_ch1(GI_Size + 1:GI_Size + FFT_Size);
        FFT_ch1 = (1/sqrt(FFT_Size)) * fft(remove_CP_ch1,FFT_Size);

       
        h2 = Rayleigh_channel(Multi_Path);
        H2 = fft(h2,FFT_Size);
        ch2 = conv(CP_ifft_data,h2);
        rx_ch2 = awgn_noise(ch2,SNR(i));
        remove_CP_ch2 = rx_ch2(GI_Size + 1:GI_Size + FFT_Size);
        FFT_ch2 = (1/sqrt(FFT_Size)) * fft(remove_CP_ch2,FFT_Size);
        

        %% SISO

        EQ_SISO = FFT_ch1./H1;
        data_SISO = base_demod(EQ_SISO,Modulation_Order);
        SISO_error = SISO_error + sum(bit_data~=data_SISO);
        %% SC
       
        EQ_SC = zeros(1,FFT_Size);

        for k = 1:FFT_Size
            if (abs(H1(k).^2)>abs(H2(k).^2))
                EQ_SC(k) = FFT_ch1(k) ./ H1(k);
            else
                EQ_SC(k) = FFT_ch2(k) ./ H2(k);
            end
        end

        data_SC = base_demod(EQ_SC,Modulation_Order);
        SC_error = SC_error + sum(bit_data~=data_SC);
        %% EGC

        EQ_EGC1 = FFT_ch1 .* exp(-1j*angle(H1));
        EQ_EGC2 = FFT_ch2 .* exp(-1j*angle(H2));
        EQ_EGC = (EQ_EGC1 + EQ_EGC2) ./ (abs(H1) + abs(H2));
        data_EGC = base_demod(EQ_EGC,Modulation_Order);
        EGC_error = EGC_error + sum(bit_data~=data_EGC);

        %% MRC
        EQ_MRC1 = FFT_ch1 .* conj(H1);
        EQ_MRC2 = FFT_ch2 .* conj(H2);
        EQ_MRC = (EQ_MRC1 + EQ_MRC2) ./ (abs(H1).^2 + abs(H2).^2);
        data_MRC = base_demod(EQ_MRC,Modulation_Order);
        MRC_error = MRC_error + sum(bit_data~=data_MRC);
        %% STBC

        bit_data_STBC = randi([0,1],1,2*Data_Size);
        modulation_STBC = base_mod(bit_data_STBC,Modulation_Order);
        STBC_mod1 = modulation_STBC(1:FFT_Size);
        STBC_mod2 = modulation_STBC(FFT_Size+1:end);
        STBC_mod3 = -conj(STBC_mod2);
        STBC_mod4 = conj(STBC_mod1);

        h3 = Rayleigh_channel(Multi_Path);
        H3 = fft(h3,FFT_Size);
        h4 = Rayleigh_channel(Multi_Path);
        H4 = fft(h4,FFT_Size);

        STBC_ifft1 = sqrt(FFT_Size) * ifft(STBC_mod1, FFT_Size);
        STBC_ifft2 = sqrt(FFT_Size) * ifft(STBC_mod2, FFT_Size);
        STBC_ifft3 = sqrt(FFT_Size) * ifft(STBC_mod3, FFT_Size);
        STBC_ifft4 = sqrt(FFT_Size) * ifft(STBC_mod4, FFT_Size);
       
        STBC_CP1 =  STBC_ifft1(FFT_Size - GI_Size + 1 : FFT_Size);
        STBC_CP2 =  STBC_ifft2(FFT_Size - GI_Size + 1 : FFT_Size);
        STBC_CP3 =  STBC_ifft3(FFT_Size - GI_Size + 1 : FFT_Size);
        STBC_CP4 =  STBC_ifft4(FFT_Size - GI_Size + 1 : FFT_Size);
       
        CP_ifft_STBC1 = [STBC_CP1,STBC_ifft1] /sqrt(2);
        CP_ifft_STBC2 = [STBC_CP2,STBC_ifft2] /sqrt(2);
        CP_ifft_STBC3 = [STBC_CP3,STBC_ifft3] /sqrt(2);
        CP_ifft_STBC4 = [STBC_CP4,STBC_ifft4] /sqrt(2);

        STBC_rx1 = conv(CP_ifft_STBC1,h3) + conv(CP_ifft_STBC2,h4);
        STBC_rx2 = conv(CP_ifft_STBC3,h3) + conv(CP_ifft_STBC4,h4);
        STBC_rx1_noise = awgn_noise(STBC_rx1,SNR(i));
        STBC_rx2_noise = awgn_noise(STBC_rx2,SNR(i));

        remove_CP_STBC1 = STBC_rx1_noise(GI_Size + 1:GI_Size + FFT_Size);
        remove_CP_STBC2 = STBC_rx2_noise(GI_Size + 1:GI_Size + FFT_Size);

        FFT_STBC1 = (1/sqrt(FFT_Size)) * fft(remove_CP_STBC1,FFT_Size);
        FFT_STBC2 = (1/sqrt(FFT_Size)) * fft(remove_CP_STBC2,FFT_Size);

        EQ_STBC1 = sqrt(2) * (conj(H3) .* FFT_STBC1 + H4 .* conj(FFT_STBC2)) ./ (abs(H3).^2 + abs(H4).^2);
        EQ_STBC2 = sqrt(2) * (conj(H4) .* FFT_STBC1 - H3 .* conj(FFT_STBC2)) ./ (abs(H3).^2 + abs(H4).^2);
        EQ_STBC = [EQ_STBC1,EQ_STBC2];

        data_STBC = base_demod(EQ_STBC,Modulation_Order);
        STBC_error = STBC_error + sum(bit_data_STBC~=data_STBC);

    end
    SISO_BER(i) = SISO_error/(Data_Size*Iteration);
    SC_BER(i) = SC_error/(Data_Size*Iteration);
    EGC_BER(i) = EGC_error/(Data_Size*Iteration);
    MRC_BER(i) = MRC_error/(Data_Size*Iteration);
    STBC_BER(i) = STBC_error/(2*Data_Size*Iteration);
end

semilogy(SNR,SISO_BER,'r*-');
hold on
semilogy(SNR,SC_BER,'gx-');
semilogy(SNR,EGC_BER,'b*-')
semilogy(SNR,MRC_BER,'k*-');
semilogy(SNR,STBC_BER,'m*-');
xlabel('SNR (dB)')
ylabel('BER')
xlim([0 30]);
ylim([1e-5 1]);
grid on
legend('SISO','SC','EGC','MRC','STBC')
