%% 读取数据
free_fall = dataloader('Data/freeFall.xls');
N = length(free_fall.time);
FS = free_fall.fs;
i_free = free_fall.signal1;
q_free = free_fall.signal2;
out_free = i_free + 1j * q_free;
out_free = reshape(out_free, 1, []);

SplitNum = 3; % 分割数量
c = 3e8; % 光速
fc = 24e9; % 雷达工作频率
T = length(out_free) / (FS * SplitNum); % 每段时间长度
num_segments = floor(N / (FS * T));
vel_segments = zeros(1, num_segments);
% 分段计算速度
for k = 1:num_segments
    % 生成时间窗
    segment_start = ceil((k-1)*FS*T) + 1;
    segment_end = floor(k*FS*T);
    segment_signal = out_free(segment_start:segment_end);
    segment_signal = segment_signal - mean(segment_signal);
    N = length(segment_signal);
    freq = (-N/2:N/2-1)*(FS/N);

    % FFT 初步估计频率
    S = fftshift(fft(segment_signal));
    S(1:round(N/2)) = 0; % 只保留正频率部分
    [first_max, first_idx] = max(abs(S));

    % 频率搜索范围设置
    freq_range = 2; % 频率搜索范围(索引)
    freq_step = 10; % 频率搜索步长
    freq_lowbound = freq(first_idx-freq_range);
    freq_upbound = freq(first_idx+freq_range);
    freq_search = freq_lowbound:freq_step:freq_upbound;

    % capon 估计频率
    R = segment_signal.' * segment_signal; % 自相关矩阵
    R = R / N; % 自相关矩阵
    R_inv = inv(R + 1e-6 * eye(N)); % 加入小量以防止奇异矩阵
    P_capon = zeros(1, length(freq_search));
    for n = 1:length(freq_search)
        steering_vector = exp(-1j*2*pi*freq_search(n)*(0:N-1)/FS).';
        P_capon(n) = 1 / (steering_vector' * R_inv * steering_vector);  %#ok<MINV>
    end
    [~, max_idx] = max(abs(P_capon));
    freq_s = freq_search(max_idx);

    figure;
    plot(freq_search, abs(P_capon));
    xlabel('频率 (Hz)');
    ylabel('幅值');
    xlim([200, 500])
    title(['第 ' num2str(k) ' 段信号 Capon 频谱估计结果']);
    
    % 计算速度
    vel_segments(k) = abs(freq_s * c) / (2 * fc);
end

p = polyfit((0:num_segments-1)*T, vel_segments, 1);
a = p(1);
fprintf('自由落体目标加速度估计结果: %.4f m/s^2\n', a);

%% 绘制速度估计结果
time_segments = (0:num_segments-1) * T;
figure;
hold on;
plot(time_segments * 1000, vel_segments, '-');
plot(time_segments * 1000, polyval(p, time_segments), '-r');
title('自由落体目标速度估计结果');
xlabel('时间 (ms)');
ylabel('速度 (m/s)');
legend('估计速度', '线性拟合');
hold off;

