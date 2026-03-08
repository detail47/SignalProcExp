start_time = 0; % 起始时间（秒）
end_time = 8e-3; % 结束时间（秒）

%% 慢速移动目标雷达回波
moveTarget = dataloader('Data/lowSpeed.xls');
moveTarget.cut_signal(start_time, end_time);
moveTarget_time = moveTarget.time;
moveTarget_tri = moveTarget.signal3;
moveTarget_I = moveTarget.signal1;
moveTarget_Q = moveTarget.signal2;
figure(Name="慢速移动目标雷达回波信号");
subplot(3,1,1);
plot(moveTarget_time, moveTarget_tri);
title('调制信号');
subplot(3,1,2);
plot(moveTarget_time, moveTarget_I);
title('I');
subplot(3,1,3);
plot(moveTarget_time, moveTarget_Q);
title('Q');

%% 快速移动目标雷达回波
fastMoveTarget = dataloader('Data/highSpeed.xls');
fastMoveTarget.cut_signal(start_time, end_time);
fastMoveTarget_time = fastMoveTarget.time;
fastMoveTarget_tri = fastMoveTarget.signal3;
fastMoveTarget_I = fastMoveTarget.signal1;
fastMoveTarget_Q = fastMoveTarget.signal2;
figure(Name="快速移动目标雷达回波信号");
subplot(3,1,1);
plot(fastMoveTarget_time, fastMoveTarget_tri);
title('调制信号');
subplot(3,1,2);
plot(fastMoveTarget_time, fastMoveTarget_I);
title('I');
subplot(3,1,3);
plot(fastMoveTarget_time, fastMoveTarget_Q);
title('Q');
