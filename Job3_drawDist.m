%% 5m 目标距离计算与绘图
% 读取5m目标回波信号数据
target5m = dataloader('Data/5mTriangleWave.xls');
N = length(target5m.time);
FS = target5m.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_5m = target5m.signal1;
q_5m = target5m.signal2;
out_5m = i_5m + 1j * q_5m;
% 计算频谱和距离
out_5m = out_5m - mean(out_5m);
fft_out_5m = fftshift(fft(out_5m));
dist_5m = calcDist(target5m);
fprintf('5m目标距离计算结果: %.6f m\n', dist_5m);
% 绘制5m目标回波信号频谱
figure;
fft_res_5m = reduceFreq(out_5m, FS, 300, 200);
fft_res_5m = fftshift(fft(fft_res_5m));
plot(freq, abs(fft_res_5m));
title('5m目标回波信号频谱(去直流, 抑制调制信号频率分量)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 10m 目标距离计算与绘图
% 读取10m目标回波信号数据
target10m = dataloader('Data/10mTriangleWave.xls');
N = length(target10m.time);
FS = target10m.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_10m = target10m.signal1;
q_10m = target10m.signal2;
out_10m = i_10m + 1j * q_10m;
% 计算频谱和距离
out_10m = out_10m - mean(out_10m);
fft_out_10m = fftshift(fft(out_10m));
dist_10m = calcDist(target10m);
fprintf('10m目标距离计算结果: %.6f m\n', dist_10m);
% 绘制10m目标回波信号频谱
figure;
fft_res_10m = reduceFreq(out_10m, FS, 300, 200);
fft_res_10m = fftshift(fft(fft_res_10m));
plot(freq, abs(fft_res_10m));
title('10m目标回波信号频谱(去直流, 抑制调制信号频率分量)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 15m 目标距离计算与绘图
% 读取15m目标回波信号数据
target15m = dataloader('Data/15mTriangleWave.xls');
N = length(target15m.time);
FS = target15m.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_15m = target15m.signal1;
q_15m = target15m.signal2;
out_15m = i_15m + 1j * q_15m;
% 计算频谱和距离
out_15m = out_15m - mean(out_15m);
fft_out_15m = fftshift(fft(out_15m));
dist_15m = calcDist(target15m);
fprintf('15m目标距离计算结果: %.6f m\n', dist_15m);
% 绘制15m目标回波信号频谱
figure;
fft_res_15m = reduceFreq(out_15m, FS, 300, 200);
fft_res_15m = fftshift(fft(fft_res_15m));
plot(freq, abs(fft_res_15m));
title('15m目标回波信号频谱(去直流, 抑制调制信号频率分量)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 计算距离函数
function R = calcDist(data)
    time = data.time;
    in = data.signal3;
    out_i = data.signal1;
    out_q = data.signal2;
    out = out_i + 1j*out_q;

    dc_in = mean(in);
    dc_out = mean(out);
    in = in - dc_in;
    out = out - dc_out;

    N = length(time);
    FS = data.fs;
    freq = (-N/2:N/2-1)*(FS/N);

    IN = fftshift(fft(in));
    [~, max_in_idx] = max(abs(IN));
    freq_in = abs(freq(max_in_idx));

    % OUT = fftshift(fft(out));
    % % 抑制回波信号中与调制信号频率相同的分量
    % suppress_bandwidth = 200; % 抑制带宽200Hz
    % idx_positive = freq >= freq_in - suppress_bandwidth / 2 & freq <= freq_in + suppress_bandwidth / 2;
    % idx_negative = freq <= -freq_in + suppress_bandwidth / 2 & freq >= -freq_in - suppress_bandwidth / 2;
    % idx = idx_positive | idx_negative;
    % OUT(idx) = 0;
    out = reduceFreq(out, FS, freq_in, 200);
    OUT = fftshift(fft(out));

    [~, max_out_idx] = max(abs(OUT));
    freq_out = abs(freq(max_out_idx));

    C = 3e8;    % 3x10^8 m/s
    K = 87.0935e6;   % 87.0935MHz/V
    T = 1/freq_in;
    B = K * (max(in) - min(in));
    R = (C * freq_out * T) / (4 * B);
end

function x = reduceFreq(x, fs, target_freq, bandwidth)
    N = length(x);
    freq = (-N/2:N/2-1)*(fs/N);
    idx_positive = freq >= target_freq - bandwidth / 2 & freq <= target_freq + bandwidth / 2;
    idx_negative = freq <= -target_freq + bandwidth / 2 & freq >= -target_freq - bandwidth / 2;
    idx = idx_positive | idx_negative;
    X = fftshift(fft(x));
    X(idx) = 0;
    x = ifft(ifftshift(X));
end
