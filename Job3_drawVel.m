%% 慢目标速度计算和绘图
% 读取慢目标回波信号数据
target_slow = dataloader('Data/lowSpeed.xls');
N = length(target_slow.time);
FS = target_slow.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_slow = target_slow.signal1;
q_slow = target_slow.signal2;
out_slow = i_slow + 1j * q_slow;
% 计算速度和频谱
[dist_slow, vel_slow] = calcVel(target_slow);
out_slow = out_slow - mean(out_slow);
fft_out_slow = fftshift(fft(out_slow));
avg_dist_slow = mean(dist_slow);
avg_vel_slow = mean(vel_slow);
fprintf('慢目标距离计算结果: %.4f m, 速度计算结果: %.4f m/s\n', avg_dist_slow, avg_vel_slow);
% 绘制慢目标回波信号频谱
figure;
plot(freq, abs(fft_out_slow));
title('慢目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 快目标速度计算和绘图
% 读取快目标回波信号数据
target_fast = dataloader('Data/highSpeed.xls');
N = length(target_fast.time);
FS = target_fast.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_fast = target_fast.signal1;
q_fast = target_fast.signal2;
out_fast = i_fast + 1j * q_fast;
% 计算速度和频谱
[dist_fast, vel_fast] = calcVel(target_fast);
out_fast = out_fast - mean(out_fast);
fft_out_fast = fftshift(fft(out_fast));
avg_dist_fast = mean(dist_fast);
avg_vel_fast = mean(vel_fast);
fprintf('快目标距离计算结果: %.4f m, 速度计算结果: %.4f m/s\n', avg_dist_fast, avg_vel_fast);
% 绘制快目标回波信号频谱
figure;
plot(freq, abs(fft_out_fast));
title('快目标回波信号频谱(去直流)');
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

    [raise_edges, fall_edges] = getTriangleEdges(in);
    period_num = min(size(raise_edges,1), size(fall_edges,1));

    C = 3e8;    % 3x10^8 m/s
    K = 87.0935e6;   % 87.0935MHz/V
    FC = 24e9; % 24GHz
    T = 1/freq_in;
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
        OUT_r = fftshift(fft(out_raise));
        OUT_f = fftshift(fft(out_fall));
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

        avg_freq_out = (freq_out_f + freq_out_r)/2;
        diff_freq_out = freq_out_f - freq_out_r;

        dist(p) = (C * avg_freq_out * T) / (4 * B);
        vel(p) = (C * diff_freq_out) / (4 * FC);
    end
end

function [raise, fall] = getTriangleEdges(signal)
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
