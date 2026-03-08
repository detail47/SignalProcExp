Amp = 2;
Bias = 1.5;
Freq = 300;

FS = 250e3;
N = 4096;

t = (0:N-1)/FS;
f = (-N/2:N/2-1)*(FS/N);
fx = @(t) Amp*sawtooth(2*pi*Freq*t, 0.5)/2 + Bias;

x_origin = fx(t);

x = x_origin - mean(x_origin);
X = fftshift(fft(x));

figure;
subplot(2,1,1);
plot(t, x_origin);
xlabel('时间 (s)');
ylabel('幅度 (V)');
title('三角波形信号');
grid on;
axis tight;
subplot(2,1,2);
plot(f, abs(X));
xlabel('频率 (Hz)');
ylabel('幅度');
title('三角波形信号的FFT(去直流)');
grid on;
xlim([-5e3, 5e3]);