%% 0.3m 间距目标距离计算与绘图
% 读取0.3m间距目标回波信号数据
target_near = dataloader('Data/0.3mdist.xls');
N = length(target_near.time);
FS = target_near.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_near = target_near.signal1;
q_near = target_near.signal2;
out_near = i_near + 1j * q_near;
% 计算频谱
out_near = out_near - mean(out_near);
fft_out_near = fftshift(fft(out_near));
% 绘制0.3m间距目标回波信号频谱
figure;
plot(freq, abs(fft_out_near));
title('0.3m间距目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);

%% 10m 间距目标距离计算与绘图
% 读取10m间距目标回波信号数据
target_far = dataloader('Data/10mdist.xls');
N = length(target_far.time);
FS = target_far.fs;
freq = (-N/2:N/2-1)*(FS/N);
i_far = target_far.signal1;
q_far = target_far.signal2;
out_far = i_far + 1j * q_far;
% 计算频谱
out_far = out_far - mean(out_far);
fft_out_far = fftshift(fft(out_far));
% 绘制10m间距目标回波信号频谱
figure;
plot(freq, abs(fft_out_far));
title('10m间距目标回波信号频谱(去直流)');
xlabel('频率 (Hz)');
ylabel('幅值');
xlim([-5e4, 5e4]);
