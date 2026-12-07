clear
clc
close all

% sygnal
fp=2000;
f1=43;
f2=204;
f3=676;
f4=274;

t = 0:1/fp:2-1/fp;

x = 0.865*sin(2*pi*f1*t) + 0.6767*sin(2*pi*f2*t) + 0.4*sin(2*pi*f3*t) + 0.2137*sin(2*pi*f4*t);


fmax=max([f1 f2 f3 f4]);
M=floor(fp/(2*fmax))+1
fp_d=fp/M

x_d=x(1:M:end);
t_d=(0:length(x_d)-1)/fp_d;

figure(1);
plot(t,x);
hold on
plot(t_d,x_d,'r.-');
xlim([0 0.05]);
xlabel('Czas [s]');
ylabel('Amplituda');
legend('Oryginalny','Po decymacji');
grid on

N=length(x);
X=fft(x);
P=abs(X).^2/(fp*N);
P=P(1:floor(N/2)+1);
P(2:ceil(N/2))=2*P(2:ceil(N/2));
f=(0:floor(N/2))*fp/N;

Nd=length(x_d);
Xd=fft(x_d);
Pd=abs(Xd).^2/(fp_d*Nd);
Pd=Pd(1:floor(Nd/2)+1);
Pd(2:ceil(Nd/2))=2*Pd(2:ceil(Nd/2));
fd=(0:floor(Nd/2))*fp_d/Nd;

figure(2);
plot(f,10*log10(P+eps), 'r');
hold on
plot(fd,10*log10(Pd+eps), 'b--');
xlabel('f [Hz]');
ylabel('GWM, dB/Hz');
legend('Oryginalny','Po decymacji');
grid on

% IIR
Fpass=300;
Fstop=fp_d/2;
Rp=1;
Rs=40;

Wp=Fpass/(fp/2);
Ws=Fstop/(fp/2);

[n_IIR,Wn]=buttord(Wp,Ws,Rp,Rs);
[b_IIR,a_IIR]=butter(n_IIR,Wn);

n_IIR
b_IIR
a_IIR

x_IIR=filter(b_IIR,a_IIR,x);
x_IIR_d=x_IIR(1:M:end);

p_IIR=roots(a_IIR);
stabilny_IIR=all(abs(p_IIR)<1)

figure(3);
zplane(b_IIR,a_IIR);
title('Bieguny i zera IIR');
grid on

[H_IIR,w]=freqz(b_IIR,a_IIR,4096);
fh=w*fp/(2*pi);
H_IIR_dB=20*log10(abs(H_IIR)+eps);

Rp_IIR=max(abs(H_IIR_dB(fh<=Fpass)))
Rs_IIR=-max(H_IIR_dB(fh>=Fstop))

figure(4);
plot(fh,H_IIR_dB);
hold on
plot([0 Fpass],[-Rp -Rp],'k--');
plot([Fstop fp/2],[-Rs -Rs],'k--');
ylim([-100 5]);
xlabel('f [Hz]');
ylabel('Wzmocnienie [dB]');
title('IIR');
grid on

impuls=[1 zeros(1,99)];
th=(0:99)/fp;
h_IIR=filter(b_IIR,a_IIR,impuls);

figure(5);
stem(th,h_IIR);
xlabel('Czas [s]');
ylabel('h[n]');
title('Odpowiedz impulsowa IIR');
grid on

faza_IIR=unwrap(angle(H_IIR));
op_IIR=-diff(faza_IIR)./diff(w);
fo=(fh(1:end-1)+fh(2:end))/2;

figure(6);
plot(fo(fo<=Fpass),op_IIR(fo<=Fpass));
xlabel('f [Hz]');
ylabel('Opoznienie [probki]');
title('Opoznienie grupowe IIR');
grid on

X_IIR=fft(x_IIR);
P_IIR=abs(X_IIR).^2/(fp*N);
P_IIR=P_IIR(1:floor(N/2)+1);
P_IIR(2:ceil(N/2))=2*P_IIR(2:ceil(N/2));

X_IIR_d=fft(x_IIR_d);
P_IIR_d=abs(X_IIR_d).^2/(fp_d*Nd);
P_IIR_d=P_IIR_d(1:floor(Nd/2)+1);
P_IIR_d(2:ceil(Nd/2))=2*P_IIR_d(2:ceil(Nd/2));

figure(7);
plot(f,10*log10(P+eps));
hold on
plot(f,10*log10(P_IIR+eps));
plot(fd,10*log10(P_IIR_d+eps),'--');
xlabel('f [Hz]');
ylabel('PSD [dB/Hz]');
title('IIR');
legend('Oryginalny','Po filtracji','Po filtracji i decymacji');
grid on

% FIR
n_FIR=40;
Fc=(Fpass+Fstop)/2;
b_FIR=fir1(n_FIR,Fc/(fp/2));
a_FIR=1;

n_FIR
b_FIR

x_FIR=filter(b_FIR,a_FIR,x);
x_FIR_d=x_FIR(1:M:end);

p_FIR=roots([1 zeros(1,n_FIR)]);
stabilny_FIR=all(abs(p_FIR)<1)

figure(8);
zplane([],p_FIR);
title('Bieguny FIR');
grid on

[H_FIR,w]=freqz(b_FIR,a_FIR,4096);
H_FIR_dB=20*log10(abs(H_FIR)+eps);

Rp_FIR=max(abs(H_FIR_dB(fh<=Fpass)))
Rs_FIR=-max(H_FIR_dB(fh>=Fstop))

figure(9);
plot(fh,H_FIR_dB);
hold on
plot([0 Fpass],[-Rp -Rp],'k--');
plot([Fstop fp/2],[-Rs -Rs],'k--');
ylim([-100 5]);
xlabel('f [Hz]');
ylabel('Wzmocnienie [dB]');
title('FIR');
grid on

h_FIR=filter(b_FIR,a_FIR,impuls);

figure(10);
stem(th,h_FIR);
xlabel('Czas [s]');
ylabel('h[n]');
title('Odpowiedz impulsowa FIR');
grid on

faza_FIR=unwrap(angle(H_FIR));
op_FIR=-diff(faza_FIR)./diff(w);

figure(11);
plot(fo(fo<=Fpass),op_FIR(fo<=Fpass));
ylim([0 n_FIR]);
xlabel('f [Hz]');
ylabel('Opoznienie [probki]');
title('Opoznienie grupowe FIR');
grid on

X_FIR=fft(x_FIR);
P_FIR=abs(X_FIR).^2/(fp*N);
P_FIR=P_FIR(1:floor(N/2)+1);
P_FIR(2:ceil(N/2))=2*P_FIR(2:ceil(N/2));

X_FIR_d=fft(x_FIR_d);
P_FIR_d=abs(X_FIR_d).^2/(fp_d*Nd);
P_FIR_d=P_FIR_d(1:floor(Nd/2)+1);
P_FIR_d(2:ceil(Nd/2))=2*P_FIR_d(2:ceil(Nd/2));

figure(12);
plot(f,10*log10(P+eps));
hold on
plot(f,10*log10(P_FIR+eps));
plot(fd,10*log10(P_FIR_d+eps),'--');
xlabel('f [Hz]');
ylabel('PSD [dB/Hz]');
title('FIR');
legend('Oryginalny','Po filtracji','Po filtracji i decymacji');
grid on