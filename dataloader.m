classdef dataloader < handle
    properties
        fs      % 采样频率
        time    % 时间向量
        signal1 % 第一个信号
        signal2 % 第二个信号
        signal3 % 第三个信号
        signal4 % 第四个信号
    end
    methods
        function obj = dataloader(path)
            if ~exist('path', 'var') || isempty(path)
                error('请提供数据文件的路径');
            end

            obj.read_fs(path);
            obj.read_data(path, obj.fs);
        end
        function read_fs(obj, path)
            data = readcell(path);
            fs_str = data{2, 4};
            units2val = struct(hz=1, khz=1e3, mhz=1e6);
            tokens = regexp(fs_str, '([\d.]+)\s*(\w+)', 'tokens');
            if isempty(tokens)
                error('无法解析采样频率字符串: %s', fs_str);
            end
            fs_value = str2double(tokens{1}{1});
            fs_unit = lower(tokens{1}{2});
            if isfield(units2val, fs_unit)
                obj.fs = fs_value * units2val.(fs_unit);
            else
                error('未知的采样频率单位: %s', fs_unit);
            end
        end
        function read_data(obj, path, fs)
            data = readtable(path, 'ReadVariableNames', false);
            N = height(data); % 数据点数量
            obj.time = (0:N-1)' / fs; % 时间向量
            obj.signal1 = data.Var1; % 第一个信号
            obj.signal2 = data.Var2; % 第二个信号
            obj.signal3 = data.Var3; % 第三个信号
            obj.signal4 = data.Var4; % 第四个信号
        end
        function resample(obj, new_fs)
            % 重采样信号到新的采样频率
            p = new_fs;
            q = obj.fs;
            obj.signal1 = resample(obj.signal1, p, q);
            obj.signal2 = resample(obj.signal2, p, q);
            obj.signal3 = resample(obj.signal3, p, q);
            obj.signal4 = resample(obj.signal4, p, q);
            N = length(obj.signal1);
            obj.time = (0:N-1)' / new_fs;
            obj.fs = new_fs;
        end
        function plot_signals(obj)
            max_val = max([max(obj.signal1), max(obj.signal2), max(obj.signal3), max(obj.signal4)]);
            min_val = min([min(obj.signal1), min(obj.signal2), min(obj.signal3), min(obj.signal4)]);
            figure;
            subplot(4,1,1);
            plot(obj.time, obj.signal1);
            title('Signal 1');
            ylim([min_val, max_val]);
            subplot(4,1,2);
            plot(obj.time, obj.signal2);
            title('Signal 2');
            ylim([min_val, max_val]);
            subplot(4,1,3);
            plot(obj.time, obj.signal3);
            title('Signal 3');
            ylim([min_val, max_val]);
            subplot(4,1,4);
            plot(obj.time, obj.signal4);
            title('Signal 4');
            ylim([min_val, max_val]);
        end
        function cut_signal(obj, start_time, end_time)
            if ~exist('start_time', 'var')
                start_time = 0;
            end
            if ~exist('end_time', 'var')
                end_time = obj.time(end);
            end
            if start_time < 0 || end_time > obj.time(end) || start_time >= end_time
                error('无效的时间范围');
            end
            % 截取信号在指定时间范围内的部分
            idx = obj.time >= start_time & obj.time <= end_time;
            obj.time = obj.time(idx);
            obj.signal1 = obj.signal1(idx);
            obj.signal2 = obj.signal2(idx);
            obj.signal3 = obj.signal3(idx);
            obj.signal4 = obj.signal4(idx);
        end
    end
end
