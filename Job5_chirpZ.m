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

%% Chirp-Z法
s = I + 1j * Q;
dc_s = mean(s);
s = s - dc_s;
N = length(s);
S = fftshift(fft(s));
freq = (-N/2:N/2-1)*(fs/N);
[~, max_s_idx] = max(abs(S));
freq_s = freq(max_s_idx);
T = 1 / fm;
R_est = (C * freq_s * T) / (4 * B);
fprintf('初步估计距离: %.4f m\n', R_est);

M = 4 * factor; % Chirp-Z变换点数
f1 = freq_s - fs/(2*factor); % 起始频率
f2 = freq_s + fs/(2*factor); % 终止频率
W = exp(-1j*2*pi*(f2 - f1)/(fs*M));
A = exp(1j*2*pi*f1/fs);
S_cz = czt(s, M, W, A);
freq_cz = f1 + (0:M-1)*(f2 - f1)/M;
[~, max_s_idx] = max(abs(S_cz));
freq_s = freq_cz(max_s_idx);
R_refined = (C * freq_s * T) / (4 * B);
fprintf('Chirp-Z估计距离: %.4f m\n', R_refined);

E = abs(R_refined - R);
fprintf('估计距离误差: %.6f m\n', E);

figure;
plot(freq, abs(S));
title('FFT变换结果频谱');
xlabel('频率 (Hz)');
ylabel('幅值');

figure;
plot(freq_cz, abs(S_cz));
title('Chirp-Z变换结果频谱');
xlabel('频率 (Hz)');
ylabel('幅值');
