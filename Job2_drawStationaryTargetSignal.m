start_time = 0; % 起始时间（秒）
end_time = 8e-3; % 结束时间（秒）

%% 5M 雷达回波
tri5m = dataloader('Data/5mTriangleWave.xls');
tri5m.cut_signal(start_time, end_time);
tri5m_time = tri5m.time;
tri5m_tri = tri5m.signal3;
tri5m_I = tri5m.signal1;
tri5m_Q = tri5m.signal2;
figure(Name="5M雷达回波信号");
subplot(3,1,1);
plot(tri5m_time, tri5m_tri);
title('调制信号');
subplot(3,1,2);
plot(tri5m_time, tri5m_I);
title('I');
subplot(3,1,3);
plot(tri5m_time, tri5m_Q);
title('Q');

%% 10M 雷达回波
tri10m = dataloader('Data/10mTriangleWave.xls');
tri10m.cut_signal(start_time, end_time);
tri10m_time = tri10m.time;
tri10m_tri = tri10m.signal3;
tri10m_I = tri10m.signal1;
tri10m_Q = tri10m.signal2;
figure(Name="10M雷达回波信号");
subplot(3,1,1);
plot(tri10m_time, tri10m_tri);
title('调制信号');
subplot(3,1,2);
plot(tri10m_time, tri10m_I);
title('I');
subplot(3,1,3);
plot(tri10m_time, tri10m_Q);
title('Q');

%% 15M 雷达回波
tri15m = dataloader('Data/15mTriangleWave.xls');
tri15m.cut_signal(start_time, end_time);
tri15m_time = tri15m.time;
tri15m_tri = tri15m.signal3;
tri15m_I = tri15m.signal1;
tri15m_Q = tri15m.signal2;
figure(Name="15M雷达回波信号");
subplot(3,1,1);
plot(tri15m_time, tri15m_tri);
title('调制信号');
subplot(3,1,2);
plot(tri15m_time, tri15m_I);
title('I');
subplot(3,1,3);
plot(tri15m_time, tri15m_Q);
title('Q');
