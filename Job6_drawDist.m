%% 5m目标正弦波速度计算与绘图
% 读取5m目标回波信号数据
target_5m = dataloader('Data/5mSineWave.xls');
N = length(target_5m.time);
FS = target_5m.fs;
freq = (-N/2:N/2-1)*(FS/N);
I_5m = target_5m.signal1;
q_5m = target_5m.signal2;
out_5m = I_5m + 1j * q_5m;
% 计算速度和频谱
[dist_5m, vel_5m] = calcVel(target_5m);
out_5m = out_5m - mean(out_5m);
fft_out_5m = fftshift(fft(out_5m));
avg_dist_5m = mean(dist_5m);
avg_vel_5m = mean(vel_5m);
fprintf('5m目标距离计算结果: %.4f m, 速度计算结果: %.4f m/s\n', avg_dist_5m, avg_vel_5m);
% 绘制5m目标回波信号频谱
figure;
plot(freq, abs(fft_out_5m));
title('5m目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 10m目标正弦波速度计算与绘图
% 读取10m目标回波信号数据
target_10m = dataloader('Data/10mSineWave.xls');
N = length(target_10m.time);
FS = target_10m.fs;
freq = (-N/2:N/2-1)*(FS/N);
I_10m = target_10m.signal1;
q_10m = target_10m.signal2;
out_10m = I_10m + 1j * q_10m;
% 计算速度和频谱
[dist_10m, vel_10m] = calcVel(target_10m);
out_10m = out_10m - mean(out_10m);
fft_out_10m = fftshift(fft(out_10m));
avg_dist_10m = mean(dist_10m);
avg_vel_10m = mean(vel_10m);
fprintf('10m目标距离计算结果: %.4f m, 速度计算结果: %.4f m/s\n', avg_dist_10m, avg_vel_10m);
% 绘制10m目标回波信号频谱
figure;
plot(freq, abs(fft_out_10m));
title('10m目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 15m目标正弦波速度计算与绘图
% 读取15m目标回波信号数据
target_15m = dataloader('Data/15mSineWave.xls');
N = length(target_15m.time);
FS = target_15m.fs;
freq = (-N/2:N/2-1)*(FS/N);
I_15m = target_15m.signal1;
q_15m = target_15m.signal2;
out_15m = I_15m + 1j * q_15m;
% 计算速度和频谱
[dist_15m, vel_15m] = calcVel(target_15m);
out_15m = out_15m - mean(out_15m);
fft_out_15m = fftshift(fft(out_15m));
avg_dist_15m = mean(dist_15m);
avg_vel_15m = mean(vel_15m);
fprintf('15m目标距离计算结果: %.4f m, 速度计算结果: %.4f m/s\n', avg_dist_15m, avg_vel_15m);
% 绘制15m目标回波信号频谱
figure;
plot(freq, abs(fft_out_15m));
title('15m目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);


%% 计算速度函数
function [dist, vel] = calcVel(data)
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

    [raise_edges, fall_edges] = getUpDown(in);
    period_num = min(size(raise_edges,1), size(fall_edges,1));

    C = 3e8;    % 3x10^8 m/s
    % K = 87.0935e6;   % 87.0935MHz/V
    K = 83.1203e6;
    FC = 24e9; % 24GHz
    % T = 1/freq_in;
    B = K * (max(in) - min(in));
    dist = zeros(1, period_num);
    vel = zeros(1, period_num);
    for p = 1:period_num
        raise_start = raise_edges(p,1);
        raise_end = raise_edges(p,2);
        fall_start = fall_edges(p,1);
        fall_end = fall_edges(p,2);
        
        out_raise = out(raise_start:raise_end);
        out_fall = out(fall_start:fall_end);
        out_raise = out_raise - mean(out_raise);
        out_fall = out_fall - mean(out_fall);
        N_r = length(out_raise);
        N_f = length(out_fall);
        OUT_r = fftshift(fft(out_raise, N_r));
        OUT_f = fftshift(fft(out_fall, N_f));
        freq_r = (-N_r/2:N_r/2-1)*(FS/N_r);
        freq_f = (-N_f/2:N_f/2-1)*(FS/N_f);

        % 抑制回波信号中与调制信号频率相同的分量
        suppress_bandwidth = 200; % 抑制带宽200Hz
        idx_positive_r = freq_r >= freq_in - suppress_bandwidth / 2 & freq_r <= freq_in + suppress_bandwidth / 2;
        idx_negative_r = freq_r <= -freq_in + suppress_bandwidth / 2 & freq_r >= -freq_in - suppress_bandwidth / 2;
        idx_r = idx_positive_r | idx_negative_r;
        OUT_r(idx_r) = 0;
        idx_positive_f = freq_f >= freq_in - suppress_bandwidth / 2 & freq_f <= freq_in + suppress_bandwidth / 2;
        idx_negative_f = freq_f <= -freq_in + suppress_bandwidth / 2 & freq_f >= -freq_in - suppress_bandwidth / 2;
        idx_f = idx_positive_f | idx_negative_f;
        OUT_f(idx_f) = 0;
        
        [~, max_out_r_idx] = max(abs(OUT_r));
        [~, max_out_f_idx] = max(abs(OUT_f));

        freq_out_r = abs(freq_r(max_out_r_idx));
        freq_out_f = abs(freq_f(max_out_f_idx));

        % Chirp-Z法进一步提高精度
        M = 1024; % Chirp-Z变换点数
        % 上升沿
        f1_r = freq_out_r - FS/(2*M); % 起始频率
        f2_r = freq_out_r + FS/(2*M); % 终止频率
        W_r = exp(-1j*2*pi*(f2_r - f1_r)/(FS*M));
        A_r = exp(1j*2*pi*f1_r/FS);
        S_cz_r = czt(out_fall, M, W_r, A_r);
        freq_cz_r = f1_r + (0:M-1)*(f2_r - f1_r)/M;
        [~, max_s_r_idx] = max(abs(S_cz_r));
        freq_out_r = freq_cz_r(max_s_r_idx);
        % 下降沿
        f1_f = freq_out_f - FS/(2*M); % 起始频率
        f2_f = freq_out_f + FS/(2*M); % 终止频率
        W_f = exp(-1j*2*pi*(f2_f - f1_f)/(FS*M));
        A_f = exp(1j*2*pi*f1_f/FS);
        S_cz_f = czt(out_raise, M, W_f, A_f);
        freq_cz_f = f1_f + (0:M-1)*(f2_f - f1_f)/M;
        [~, max_s_f_idx] = max(abs(S_cz_f));
        freq_out_f = freq_cz_f(max_s_f_idx);

        avg_freq_out = (freq_out_f + freq_out_r)/2;
        diff_freq_out = freq_out_f - freq_out_r;

        dist(p) = (C * avg_freq_out) / (2 * B/2 * 2 * pi * freq_in);
        vel(p) = (C * diff_freq_out) / (4 * FC);
    end
end

%% 获取上升沿和下降沿函数
function [raise, fall] = getUpDown(signal)
    % raise: [start_idx, end_idx] * Num
    % fall: [start_idx, end_idx] * Num
    s = signal(:);
    S = fft(s);
    N = length(s);
    [~, max_idx] = max(abs(S(1:floor(N/2))));
    freq_peak = (max_idx-1)/N;
    angle_peak = angle(S(max_idx));
    max_periods = floor(N*freq_peak);
    periods = -1:max_periods+1;
    raise_start = round((2*pi*periods - angle_peak)/(2*pi*freq_peak));
    fall_start = round((2*pi*periods + pi - angle_peak)/(2*pi*freq_peak));
    raise_end = raise_start + round(0.5/freq_peak);
    fall_end = fall_start + round(0.5/freq_peak);
    for p = length(raise_start):-1:1
        if raise_start(p) < 1 || raise_end(p) > N
            raise_start(p) = [];
            raise_end(p) = [];
        end
        if fall_start(p) < 1 || fall_end(p) > N
            fall_start(p) = [];
            fall_end(p) = [];
        end
    end
    raise = [raise_start(:), raise_end(:)];
    fall = [fall_start(:), fall_end(:)];
end
