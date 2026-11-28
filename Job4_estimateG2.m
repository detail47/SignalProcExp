%% 读取自由落体数据
free_fall = dataloader('Data/freeFall.xls');
FS = free_fall.fs;
c = 3e8;
fc = 24e9;
lambda = c / fc;
signal = reshape(free_fall.signal1 + 1j * free_fall.signal2, 1, []);
signal = signal - mean(signal);
N = numel(signal);
assert(N >= 3 && all(isfinite(signal)) && sum(abs(signal).^2) > 0, ...
    '输入信号必须包含至少三个有限样本，且去均值后能量非零。');
t = (0:N-1) / FS;
t_center = (t(1) + t(end)) / 2;
tau = t - t_center;
duration = t(end) - t(1);

%% CZT 估计观测中点的中心速度
% 与 Job4_estimateG 一致，搜索正多普勒频率；加速度保留正负号。
% 对称 Hann 窗突出观测中点附近的频率，减小端点的影响。
window = 0.5 - 0.5 * cos(2*pi*(0:N-1)/(N-1));
windowed_signal = signal .* window;
fft_freq = (-floor(N/2):ceil(N/2)-1) * (FS/N);
fft_power = abs(fftshift(fft(windowed_signal))).^2;
fft_power(fft_freq <= 0) = 0;
[~, coarse_idx] = max(fft_power);
coarse_freq = fft_freq(coarse_idx);

accel_limit = 50;                  % 加速度范围
accel_step = 0.01;                 % 加速度网格间隔 (m/s^2)
freq_resolution = FS / N;
% 覆盖最大加速度在半个观测时长内造成的频率变化及 FFT 峰误差。
freq_half_width = max(2*freq_resolution, ...
    (2/lambda)*accel_limit*duration/2);
czt_f_low = max(0, coarse_freq - freq_half_width);
czt_f_high = min(FS/2, coarse_freq + freq_half_width);
czt_points = 4097;
czt_df = (czt_f_high - czt_f_low) / (czt_points - 1);
czt_freq = czt_f_low + (0:czt_points-1) * czt_df;
czt_spectrum = czt(windowed_signal, czt_points, ...
    exp(-1j*2*pi*czt_df/FS), exp(1j*2*pi*czt_f_low/FS));
[~, center_idx] = max(abs(czt_spectrum).^2);
center_freq = czt_freq(center_idx);
center_velocity = lambda * center_freq / 2;
fprintf('CZT 中心速度估计: %.6f m/s (t = %.6f s)\n', ...
    center_velocity, t_center);

%% 速度-加速度二维匹配滤波器组
% 匀加速回波模型（v 为观测中点速度）：
% s(tau) = A * exp(1j*(4*pi/lambda)*(v*tau + a*tau.^2/2))。
% P(v,a) = |sum(s .* conj(template(v,a)))|^2 / (N*sum(|s|^2))。
% 每个 a 先补偿二次相位，再用 CZT 同时计算整个速度网格的匹配输出。
% CZT 使用从零开始的采样时刻，仅引入与速度有关的常相位，不影响功率。
velocity_resolution = lambda * freq_resolution / 2;
velocity_half_width = accel_limit*duration/2 + 2*velocity_resolution;
velocity_low = max(0, center_velocity - velocity_half_width);
velocity_high = min(lambda*FS/4, center_velocity + velocity_half_width);
velocity_points = max(3, ceil((velocity_high-velocity_low) / ...
    (velocity_resolution/16)) + 1);
velocity_grid = linspace(velocity_low, velocity_high, velocity_points);
accel_grid = -accel_limit:accel_step:accel_limit;
matched_f_low = 2*velocity_grid(1)/lambda;
matched_df = 2*(velocity_grid(2)-velocity_grid(1))/lambda;
matched_w = exp(-1j*2*pi*matched_df/FS);
matched_start = exp(1j*2*pi*matched_f_low/FS);
signal_energy = sum(abs(signal).^2);
filter_power = zeros(numel(accel_grid), velocity_points);

for ia = 1:numel(accel_grid)
    accel = accel_grid(ia);
    compensated_signal = signal .* exp(-1j*2*pi*accel/lambda*tau.^2);
    matched_output = czt(compensated_signal, velocity_points, ...
        matched_w, matched_start);
    filter_power(ia, :) = abs(matched_output).^2 / (N*signal_energy);
end

[peak_power, peak_idx] = max(filter_power(:));
[accel_idx, velocity_idx] = ind2sub(size(filter_power), peak_idx);
velocity_est = velocity_grid(velocity_idx);
accel_est = accel_grid(accel_idx);
initial_velocity_est = velocity_est - accel_est*t_center;
fprintf('二维匹配滤波中心速度: %.6f m/s\n', velocity_est);
fprintf('二维匹配滤波起始速度: %.6f m/s\n', initial_velocity_est);
fprintf('二维匹配滤波加速度: %.4f m/s^2\n', accel_est);
fprintf('峰值归一化匹配功率: %.6f\n', peak_power);
if accel_idx == 1 || accel_idx == numel(accel_grid) || ...
        velocity_idx == 1 || velocity_idx == numel(velocity_grid)
    warning('Job4_estimateG2:PeakAtBoundary', ...
        '匹配峰位于搜索边界，请检查速度或加速度搜索范围。');
end

%% 绘制 CZT 频谱及二维滤波功率图
figure;
czt_power = abs(czt_spectrum).^2;
plot(lambda*czt_freq/2, 10*log10(max(czt_power/max(czt_power), eps)));
hold on;
xline(center_velocity, '--r', 'CZT 中心速度');
hold off;
grid on;
xlabel('速度 (m/s)');
ylabel('相对峰值功率 (dB)');
title('CZT 中心速度估计');

filter_power_db = 10*log10(max(filter_power/peak_power, eps));
figure;
imagesc(velocity_grid, accel_grid, filter_power_db);
axis xy;
colormap(turbo);
cb = colorbar;
cb.Label.String = '相对峰值匹配功率 (dB)';
clim([-40, 0]);
hold on;
plot(velocity_est, accel_est, 'wx', 'LineWidth', 2, 'MarkerSize', 12);
xline(center_velocity, '--w', 'CZT 中心速度');
hold off;
xlabel('观测中点速度 (m/s)');
ylabel('加速度 (m/s^2)');
title(sprintf('二维匹配滤波功率：v = %.4f m/s，a = %.2f m/s^2', ...
    velocity_est, accel_est));