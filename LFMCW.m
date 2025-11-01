clear;clc;close all;
B = 80e6;%带宽为80MHz  
Tc = 10e-6;%脉宽Tc = 10us,
S = B/Tc;%调频率
Fs = 1.25*B;Ts = 1/Fs;%采样率 保证过采样因子在1.1~1.4之间
N = Tc/Ts;%采样点数 
t = (-N/2:N/2-1)*Ts;
fc = 0;%载波频率为0->基带复线性调频信号
St = exp(1i*2*pi*(fc*t+1/2*S*t.^2));%基带复线性调频信号
ft = fc+S.*t;%信号频率与时间呈线性关系
xt_re = real(St);%信号实部
xt_im = imag(St);%信号虚部
xt_phi = 2*pi*(fc*t+1/2*S*t.^2);%信号相位
Xt = fftshift(fft((St)));%信号经离散傅里叶变换后进行fftshift，零频位于序列中心
f = (-N/2:N/2-1)/N;%频率归一化
phase = unwrap(atan2(imag(Xt),real(Xt)));%频谱的相位做相位解缠处理
phase = phase - min(phase);

figure;
subplot(2,3,1);
plot(t.*1e6,xt_re);
xlim([-5, 5]);
title('信号实部');
xlabel('时间(\mus)')
ylabel('幅度','rotation',90)

subplot(2,3,4);
plot(t.*1e6,xt_im);
title('信号虚部');
xlabel('时间(\mus)')
ylabel('幅度','rotation',90)
xlim([-5, 5]);

subplot(2,3,2);
plot(t.*1e6,ft./1e6);
title('信号频率');
xlabel('时间(\mus)')
ylabel('频率(MHz)','rotation',90)
xlim([-5, 5]);

subplot(2,3,5);
plot(t.*1e6,xt_phi);
title('信号相位');
xlabel('时间(\mus)')
ylabel('弧度','rotation',90)
xlim([-5, 5]);

subplot(2,3,3);

plot(f,abs(Xt));
title('频谱幅度');
xlabel('归一化频率')
ylabel('幅度','rotation',90)


subplot(2,3,6);
plot(f,phase); 
title('频谱相位');
xlabel('归一化频率')
ylabel('弧度','rotation',90)



