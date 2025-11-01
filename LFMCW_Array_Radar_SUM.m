clear;clc;close all;
%%% LFMCW_Array_Radar.m 是设置了4个点目标 并且是单独分析的，通过hold on将其画在一个图上。
%%% 本程序（LFMCW_Array_Radar_SUM.m） 设置4个点目标 单独产生的回波信号是叠加在一起同时分析的。
%% Radar Specifications 
c = 3e8;                            % 光速
fc= 77e9;                           % 起始频率   
lambda = c/fc;                      % 起始频率波长
Antenna_num = 128;                  % 天线数量
Nf=128;                             % 一帧中Chirp信号的数量                 
Ns=1024;                            % ADC采样点数
maxR = 1000;                        % 雷达最大探测距离
range_res = 0.1;                    % 距离分辨率
B = c / (2*range_res);              % 带宽
Tchirp = 5.5 * 2 * maxR/c;          % 扫频时间 (x-axis), 至少是最大探测距离时延的5~6倍
slope = B/Tchirp;                   % 调频率
vel_res = lambda/(2*Tchirp*Nf);     % 速度分辨率
Fs=Ns/Tchirp;                       % 模拟信号采样频率
max_vel = lambda/(4*Tchirp);        % 最大相对速度 m/s
angle_max = 90;                     % 最大角视场
d = lambda/(2*sind(angle_max));     % 阵列天线之间的距离
angle_res = (lambda/(Antenna_num*d))*180/pi; % 角度分辨率
f_IFmax= (slope*2*maxR)/c ;         % 最高中频频率
%% 设置目标距离、速度和角度
Target_num = 4;
range = [10;20;40;60]; % 目标距离
vel = [0;5;-10;20]; % 目标速度 负号代表目标靠近雷达 正号代表目标原理雷达
angle = [-30;10;20;40]; % 目标角度
%% 产生FMCW波
t=linspace(0,Nf*Tchirp,Ns*Nf); % 全时间的采样点
t_slow = floor(t./Tchirp)*Tchirp; %慢时间
t_fast = t-t_slow; %快时间
range = repmat(range,1,Ns*Nf);
vel = repmat(vel,1,Ns*Nf);
angle = repmat(angle,1,Ns*Nf);
Rt = range + vel.*t; % 距离 
Tx  = exp(1j*2*pi*(fc*t + 1/2*slope*t_fast.^2)); % 发射信号  复数表示的谐波信号只有单边谱 cos+jsin => 正好在频域可以抵消一个谱峰

%% 混频
Mix = zeros(Antenna_num,Target_num,length(t_fast));
for k = 1:Antenna_num
    Rx  = exp(1j*2*pi*(fc*(t-((2*Rt+(k-1)*d*sind(angle))./c)) + (1/2)*slope * (t_fast-((2*Rt+(k-1)*d*sind(angle))./c)).^2)); % 接收信号 
    Mix_temp = conj(Rx).*Tx; % 混频 得到差频
    Mix_temp = Mix_temp+awgn(Mix_temp,20,'measured');%增加高斯白噪声
    Mix(k,:,:) = Mix_temp;
end
MixFFT1d = squeeze(sum(Mix,2));
MixFFT1d = reshape(MixFFT1d, [Antenna_num,Ns, Nf]); % 划分Nd个chirp信号 仿真单一目标

%% 原始信号
figure(1);
subplot(2,1,1);
t_axis = linspace(0,Tchirp,Ns);
Mix_fft1d_temp2 = reshape(MixFFT1d(1,:,1),[1,Ns]);
plot(t_axis,abs(Mix_fft1d_temp2)); 
% title('中频信号');
xlim([0,t_axis(end)]);
xlabel('时间(s)')
ylabel('幅度(A)')

subplot(2,1,2);
range_axis = range_res*(0:Ns-1);
plot(range_axis,abs(fft(Mix_fft1d_temp2)));
% title('中频信号FFT');
xlim([0,range_axis(end)]);
xlabel('距离(m)')
ylabel('幅度(A)')

%% 各通道中个目标的距离FFT
for k = 1:Antenna_num
    for i=1:Target_num
        signal_fft(k,:,:) = ((fft(MixFFT1d(k,:,:), Ns)));
    end
end
% 距离FFT画图 通道一
figure(2)
f = linspace(0,Fs,Ns);
t_axis = linspace(0,Nf*Tchirp,Nf);
range_axis = f*c/(2*slope);
subplot(121)
signal_fft_temp = reshape(signal_fft(1,:,:),[Ns,Nf]);
mesh(t_axis,range_axis,(abs(signal_fft_temp./max(signal_fft_temp))));
ylabel('距离/m');
ylim([0,Fs*c/(2*slope)])
xlabel('时间/s');
xlim([0,Nf*Tchirp]);
zlabel('幅值');
title('第一个接收通道的距离维FFT')
view(2);
% end
% 距离FFT画图 通道六
subplot(122)
signal_fft_temp = reshape(signal_fft(6,:,:),[Ns,Nf]);
mesh(t_axis,range_axis,(abs(signal_fft_temp./max(signal_fft_temp))));
ylabel('距离/m');
ylim([0,Fs*c/(2*slope)])
xlabel('时间/s');
xlim([0,Nf*Tchirp]);
zlabel('幅度');
title('第六个接收通道的距离维FFT')
view(2);
% end

%% 各通道的多普勒FFT
for k = 1:Antenna_num
    for i=1:Ns
        signal_fft2_temp(i,:) = fftshift(fft(signal_fft(k,i,:)));
    end
    signal_fft2(k,:,:)=signal_fft2_temp;
end
doppler_axis = vel_res*((-Nf/2:Nf/2-1));%linspace(-Nd/2,Nd/2,Nd);
range_axis = range_res*(0:Ns-1);%linspace(0,Nr,Nr);
% 绘画R-D图
figure(3);
% 第一个通道四个目标的R-D图
subplot(121);
signal_fft2_temp2 = reshape(signal_fft2(1,:,:),[Ns,Nf]);
mesh(doppler_axis,range_axis,(abs(signal_fft2_temp2)));
xlabel('速度(m/s)');
xlim([doppler_axis(1),doppler_axis(Nf)]);
ylabel('距离(m)');
ylim([0,range_axis(Ns)]);
zlabel('Amplitude[dB]');
title('第一个通道的R-D图');
view(2);
% 第六个通道四个目标的R-D图
subplot(122);
signal_fft2_temp2 = reshape(signal_fft2(6,:,:),[Ns,Nf]);
mesh(doppler_axis,range_axis,(abs(signal_fft2_temp2)));
xlabel('速度(m/s)');
xlim([doppler_axis(1),doppler_axis(Nf)]);
ylabel('距离(m)');
ylim([0,range_axis(Ns)]);
zlabel('幅度(dB)');
title('第六个通道的R-D图');
colorbar;
view(2);
%% 全通道的三维FFT 
nFFTAngle = 128; 
angle_axis = asin(linspace(-pi,pi,nFFTAngle).*lambda/(2*pi*d))*180/pi;
% angle_axis = angle_res*(-nFFTAngle/2:nFFTAngle/2-1)*(Antenna_num/nFFTAngle);
figure(4);
% 查找距离FFT和多普勒FFT最大的单元进行三维FFT
% 通过RD图读出所要存在目标的位置（目标在singal_fft2的索引），对其进行角度FFT
Ir = [101,201,401,602];
Iv = [65,77,41,114];
for i = 1:4
    signal_fft3_temp = signal_fft2(:,Ir(i),Iv(i));
    signal_fft3 = fftshift(fft(signal_fft3_temp,nFFTAngle));
    plot(angle_axis,(abs(signal_fft3)));
    hold on
end
xlabel('角度(°)');
xlim([-90,90]);
ylabel('幅度(dB)');
legend('目标1','目标2','目标3','目标4');
title('角度FFT');

%% CFAR implementation
Nd=128; % 一帧chirp信号的数量                 
Nr=1024; % ADC采样点数
RDM =squeeze(abs(signal_fft2(1,:,:)));
n_train_cells = 8;
n_train_bands = 8;
%test (CUT) for accurate estimation
n_guard_cells = 4;
n_guard_bands = 4;
offset = 1.4;
noise_level = zeros(1,1);
RDM = RDM / max(RDM(:));
for row0 = n_train_cells + n_guard_cells + 1 : Nr - (n_train_cells + n_guard_cells)
  for col0 = n_train_bands + n_guard_bands + 1 : (Nd) - (n_train_bands + n_guard_bands)
    noise_level = zeros(1, 1);
    for row1 = row0 - (n_train_cells + n_guard_cells) : row0 + (n_train_cells + n_guard_cells)
      for col1 = col0 - (n_train_bands + n_guard_bands) : col0 + (n_train_bands + n_guard_bands)
        if (abs(row0 - row1) > n_guard_cells || abs(col0 - col1) > n_guard_bands)
          noise_level = noise_level + db2pow(RDM(row1, col1));
        end
      end
    end
    % Calculate threshold from noise average then add the offset
    thresh = pow2db(noise_level / (2 * (n_train_bands + n_guard_bands + 1) * 2 * (n_train_cells + n_guard_cells + 1) - (n_guard_cells * n_guard_bands) - 1));
    thresh = thresh + offset;

    CUT = RDM(row1-(n_train_cells + n_guard_cells) ,col1-(n_train_bands + n_guard_bands));
    if (CUT < thresh)
      RDM(row0, col0) = 0;
    else
      RDM(row0, col0) = 1;
    end

  end
end
RDM(RDM~=0 & RDM~=1) = 0;

figure('Name', 'CA-CFAR Filtered RDM')
mesh(doppler_axis,range_axis,RDM);
title( 'CA-CFAR Filtered RDM surface plot');
xlabel('Speed[m/s]');
ylabel('Range[m]');
zlabel('Amplitude[dB]');
view(2);
xlim([-25 25]);
ylim([0 100]);
% %% ending 
