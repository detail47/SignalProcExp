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

%% 谱最大值估计法
s = I + 1j * Q;
dc_s = mean(s);
s = s - dc_s;
N = length(s);
S = fftshift(fft(s));
S_abs = abs(S);
S_abs(1:round(N/2)) = 0; % 只保留正频率部分
freq = (-N/2:N/2-1)*(fs/N);
[~, first_peak_idx] = max(S_abs);
fa = freq(first_peak_idx);
S_abs(first_peak_idx) = 0;
[~, second_peak_idx] = max(S_abs);
fc = freq(second_peak_idx);
if abs(first_peak_idx - second_peak_idx) ~= 1
    warning('谱峰值不相邻，结果可能不准确');
end

ka = calc_spectrum_val(s, fa, fs);
kc = calc_spectrum_val(s, fc, fs);
inv_flag = sign(fa - fc);

dist_threshold = 5e-3; % 误差阈值 5 mm
e_threshold = (dist_threshold * 4 * B * fm) / C; % 频率误差阈值
max_iter = 1e3; % 最大迭代次数
iter = 0;
while true
    % 最大迭代次数限制
    iter = iter + 1;
    if iter > max_iter
        break;
    end

    % 估计误差
    K = (ka - kc) / ka;
    e = (K - 1) * (fa - fc) / (K - 2);
    if abs(e) < e_threshold
        break;
    end

    % 误差修正
    e_fix = sign(e) * e_threshold * inv_flag;
    fa = fa + e_fix;
    fc = fc + e_fix;
    
    % 重新计算频谱
    ka = calc_spectrum_val(s, fa, fs);
    kc = calc_spectrum_val(s, fc, fs);
end
freq_s = fa;
R_refined = (freq_s * C) / (4 * B * fm);
fprintf('谱最大值估计法最终距离: %.4f m\n', R_refined);

E = abs(R_refined - R);
fprintf('迭代次数: %d\n', iter);
fprintf('估计距离误差: %.6f m\n', E);

figure;
plot(freq, abs(S));
title('FFT变换结果频谱');
xlabel('频率 (Hz)');
ylabel('幅值');

figure;
freq_range = linspace(fa - 500, fa + 500, 1000);
magnitude_range = arrayfun(@(f) calc_spectrum_val(s, f, fs), freq_range);
plot(freq_range, magnitude_range);
title('谱最大值估计法结果附近频谱');
xlabel('频率 (Hz)');
ylabel('幅值');

%% 计算单频点频谱值的函数
function k = calc_spectrum_val(s, f, fs)
    N = length(s);
    exp_vec = exp(-1j * 2 * pi * f * (0:N-1) / fs);
    S_f = sum(s .* exp_vec);
    k = abs(S_f);
end
