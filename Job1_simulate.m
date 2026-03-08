%% 系统参数
fm = 300;               % 调制频率 300 Hz
B = 200e6;              % 扫频带宽 200 MHz
fs = 250e3;             % 采样率 250 KHz
c = 3e8;                % 光速

%% 仿真参数
R = 2;                  % 目标距离 2 m
init_phase = pi/6;      % 初始相位
V_dc = 2.5;             % 直流偏置
A = 1.0;                % 信号幅度
time_unit = 4e-6;      % 时间单位 4 us
simulate_cycle = 2000;    % 仿真周期数
total_time = simulate_cycle * time_unit;  % 总时间长度
t = 0 : 1/fs : total_time;  % 时间轴

%% 仿真
% 信号生成
m_t = @(t) sawtooth(2 * pi * fm * t, 0.5) * 0.5 + 0.5; % 调制信号 (三角波)
tau = 2 * R / c;        % 往返时延
Freq_Tx = B * m_t(t);               % 发射信号瞬时频率
Freq_Rx = B * m_t(t - tau);        % 接收信号瞬时频率

% 计算差拍信号
Freq_beat = Freq_Tx - Freq_Rx;
Phase_beat = 2 * pi * cumtrapz(t, Freq_beat) + init_phase;
signal = V_dc + A * cos(Phase_beat);

%% 绘图
figure;
plot(t / time_unit, signal, 'b', 'LineWidth', 1);
grid on;
xlabel('时间轴/4us');
ylabel('电压值');
title(['雷达差拍信号 (R=', num2str(R), 'm, \phi_0=', num2str(init_phase), 'rad)']);
axis([0 simulate_cycle 1.5 3.5]);
