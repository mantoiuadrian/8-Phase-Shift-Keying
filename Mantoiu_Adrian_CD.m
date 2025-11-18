close all 
clear all
clc

%%Parametri
L = 150;         
M = 8;             
k = log2(M);       
SNR = 25;          
alpha = 0.77;      
span = 1;        
fc = 90;           
K = 60;            


Rb = 150;          
spb = 6;           


Rs = Rb / k;      
Tb = 1 / Rb;       
Ts = 1 / Rs;       
sps = spb * k;    
Fs = Rb * spb;     

if Fs <= 2*fc
    disp('Frecventa de esantionare Fs nu respecta criteriul Nyquist!');
end

%%Generare date
numSymbols = ceil(L / k);
L_bits = numSymbols * k;
bits = randi([0,1], L_bits ,1);
simb = bit2int(bits,k);

%%Emisie

simb_diff = zeros(length(simb), 1);
last_symbol = 0;
for i = 1:length(simb)
    simb_diff(i) = mod(simb(i) + last_symbol, M);
    last_symbol = simb_diff(i);
end

s_psk = pskmod(simb_diff, M, pi/M); 
tx = comm.RaisedCosineTransmitFilter('Shape', 'Square root', ...
    'RolloffFactor', alpha, 'FilterSpanInSymbols', span, ...
    'OutputSamplesPerSymbol', sps);
s_filtrat = tx(s_psk);

t = (0:length(s_filtrat)-1)' / Fs;
I = real(s_filtrat);
Q = imag(s_filtrat);
s_mod = I.*cos(2*pi*fc*t) - Q.*sin(2*pi*fc*t);

%%Canal de comunicatie
if isinf(SNR)
    rx = s_mod;
else
    rx = awgn(s_mod, SNR, 'measured');
end

%%Demodulator (Sincronizare Purtatoare)
rx_I = rx * 2 .* cos(2*pi*fc*t);
rx_Q = rx * (-2) .* sin(2*pi*fc*t);
s_rx_nefiltrat = complex(rx_I, rx_Q);

sincro_purt = comm.CarrierSynchronizer('Modulation','8PSK', ...
    'SamplesPerSymbol',sps,'DampingFactor',1.0, ...
    'NormalizedLoopBandwidth',0.01);
s_rx_sinc = sincro_purt(s_rx_nefiltrat);

rx_filtru_sinc = comm.RaisedCosineReceiveFilter('Shape', 'Square root', ...
    'RolloffFactor', alpha, 'FilterSpanInSymbols',span, ...
    'InputSamplesPerSymbol', sps, 'DecimationFactor', sps);
s_rx_simb_sinc = rx_filtru_sinc(s_rx_sinc);

out_simb_raw = pskdemod(s_rx_simb_sinc, M, pi/M);

%Decodare Diferentiala Manuala
out_simb = zeros(length(out_simb_raw), 1);
last_symbol_rx = 0;
for i = 1:length(out_simb_raw)
    out_simb(i) = mod(out_simb_raw(i) - last_symbol_rx, M);
    last_symbol_rx = out_simb_raw(i);
end

out_bit = int2bit(out_simb, k);
out_final = out_bit;
in_final = bits;
rx_simb_final = s_rx_simb_sinc;

%%BER
delay_bits = finddelay(in_final, out_final);
if isempty(delay_bits)
    delay_bits = 0;
end

calc_er = comm.ErrorRate('ReceiveDelay', delay_bits);
BER = calc_er(in_final, out_final);

BER_calc = BER(1);
nr_erori = BER(2);
bits_procesati = BER(3);

%%Afisare si Grafice
samples_to_plot = K * spb;
start_plot_index = floor(span * sps / 2) + 1;
final_plot_index = start_plot_index + samples_to_plot - 1;
sample_indices = start_plot_index : final_plot_index;

if final_plot_index <= length(s_mod)
    s_plotat = s_mod(sample_indices);
else
    s_plotat = s_mod(1:end);
    K = length(s_plotat)/spb;
end

t_plot_bit_periods = linspace(0, K, length(s_plotat));

figure()
plot(t_plot_bit_periods, s_plotat)
title(['Semnal Modulat 8PSK ']);
xlabel(['Timp (Perioade de Bit, Tb)']);
ylabel('Amplitudine');
grid on;

refConst = pskmod(0:M-1, M, pi/M);
constDiag = comm.ConstellationDiagram('Title', 'Constelatie la Receptor', ...
    'ReferenceConstellation', refConst, ...
    'XLimits', [-1.5 1.5], 'YLimits', [-1.5 1.5]);
constDiag(rx_simb_final);

disp('Rezultate simulare')
fprintf('SNR= %.2f dB\n', SNR);
fprintf('BER= %e\n', BER_calc);
fprintf('Numarul de erori= %d\n', nr_erori);
fprintf('Biti procesati= %d\n', bits_procesati);

figure('Name', 'Comparatie Biti Transmisi vs Receptionati');
tx_plot_data = bits(1:K);
start_rx = delay_bits + 1;
end_rx = start_rx + K - 1;

if end_rx > length(out_bit)
    end_rx = length(out_bit);
    len = end_rx - start_rx + 1;
    tx_plot_data = tx_plot_data(1:len);
end

rx_plot_data = out_bit(start_rx : end_rx);
axa_timp_biti = 0:length(tx_plot_data)-1;

subplot(2,1,1);
stairs(axa_timp_biti, tx_plot_data, 'b', 'LineWidth', 2);
title('Biti Transmisi (Intrare)');
ylabel('Nivel Logic');
ylim([-0.2 1.2]);
xlim([0 K]);
grid on;

subplot(2,1,2);
stairs(axa_timp_biti, rx_plot_data, 'r--', 'LineWidth', 2);
title(['Biti Receptionati (Iesire) - cu intarziere']);
xlabel('Index Bit');
ylabel('Nivel Logic');
ylim([-0.2 1.2]);
xlim([0 K]);
grid on;


