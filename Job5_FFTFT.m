%% 系统参数
fm = 200;               % 调制频率 200 Hz
B = 200e6;              % 扫频带宽 200 MHz
fs = 250e3;             % 采样率 250 KHz
C = 3e8;                % 光速

%% 仿真参数
factor = 100;
R = 15;
init_phase = pi/6;      % 初始相位
V_dc = 2.5;             % 直流偏置
A = 1.0;                % 信号幅度
total_time = 1e-3;         % 仿真总时间
t = 0 : 1/fs : total_time;  % 时间轴

%% 仿真
% 信号生成
m_t = @(t) sawtooth(2 * pi * fm * t, 0.5) * 0.5 + 0.5; % 调制信号 (三角波)
tau = 2 * R / C;        % 往返时延
Freq_Tx = B * m_t(t);               % 发射信号瞬时频率
Freq_Rx = B * m_t(t - tau);        % 接收信号瞬时频率

% 计算差拍信号
Freq_beat = Freq_Tx - Freq_Rx;
Phase_beat = 2 * pi * cumtrapz(t, Freq_beat) + init_phase;
I = V_dc + A * cos(Phase_beat);
Q = V_dc + A * sin(Phase_beat);

%% FFT + FT法
s = I + 1j * Q;
dc_s = mean(s);
s = s - dc_s;
N = length(s);
S = fftshift(fft(s));
S_abs = abs(S);
S_abs(1:round(N/2)) = 0; % 只保留正频率部分
freq = (-N/2:N/2-1)*(fs/N);
[~, first_peak_idx] = max(S_abs);
first_peak = freq(first_peak_idx);
S_abs(first_peak_idx) = 0;
[~, second_peak_idx] = max(S_abs);
second_peak = freq(second_peak_idx);
if abs(second_peak_idx - first_peak_idx) ~= 1
    warning('谱峰值不相邻，结果可能不准确');
end

% 在first_peak和second_peak之间插入factor-1个点
interp_freqs = linspace(first_peak, second_peak, factor + 1);
interp_magnitudes = zeros(1, factor + 1);
% DFT计算插值点的幅值
for k = 1:length(interp_freqs)
    f = interp_freqs(k);
    exponent = -1j * 2 * pi * f * (0:N-1) / fs;
    dft_value = sum(s .* exp(exponent));
    interp_magnitudes(k) = abs(dft_value);
end
[~, max_interp_idx] = max(interp_magnitudes);
estimated_freq = interp_freqs(max_interp_idx);
estimated_R = (estimated_freq * C) / (4 * B * fm);
fprintf('FFT+FT估计距离: %.4f m\n', estimated_R);

E = abs(estimated_R - R);
fprintf('估计距离误差: %.6f m\n', E);

figure;
plot(freq, abs(S));
title('FFT变换结果频谱');
xlabel('频率 (Hz)');
ylabel('幅值');

figure;
plot(interp_freqs, interp_magnitudes);
title('FFT+FT插值结果频谱');
xlabel('频率 (Hz)');
ylabel('幅值');
