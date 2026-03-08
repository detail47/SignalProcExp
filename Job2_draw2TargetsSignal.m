start_time = 0; % 起始时间（秒）
end_time = 8e-3; % 结束时间（秒）

%% 相距0.3m目标雷达回波
draw2Targets = dataloader('Data/0.3mdist.xls');
draw2Targets.cut_signal(start_time, end_time);
draw2Targets_time = draw2Targets.time;
draw2Targets_tri = draw2Targets.signal3;
draw2Targets_I = draw2Targets.signal1;
draw2Targets_Q = draw2Targets.signal2;
figure(Name="相距0.3m目标雷达回波信号");
subplot(3,1,1);
plot(draw2Targets_time, draw2Targets_tri);
title('调制信号');
subplot(3,1,2);
plot(draw2Targets_time, draw2Targets_I);
title('I');
subplot(3,1,3);
plot(draw2Targets_time, draw2Targets_Q);
title('Q');

%% 相距10m目标雷达回波
draw2Targets_10m = dataloader('Data/10mdist.xls');
draw2Targets_10m.cut_signal(start_time, end_time);
draw2Targets_10m_time = draw2Targets_10m.time;
draw2Targets_10m_tri = draw2Targets_10m.signal3;
draw2Targets_10m_I = draw2Targets_10m.signal1;
draw2Targets_10m_Q = draw2Targets_10m.signal2;
figure(Name="相距10m目标雷达回波信号");
subplot(3,1,1);
plot(draw2Targets_10m_time, draw2Targets_10m_tri);
title('调制信号');
subplot(3,1,2);
plot(draw2Targets_10m_time, draw2Targets_10m_I);
title('I');
subplot(3,1,3);
plot(draw2Targets_10m_time, draw2Targets_10m_Q);
title('Q');
