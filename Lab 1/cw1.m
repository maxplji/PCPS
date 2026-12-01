[x, fp] = audioread('dzwiek1_gitara.mp3');

t = (0:length(x)-1)' / fp;


sygnal = x(:,1);
N = length(sygnal);
X = fft(sygnal);
P = abs(X).^2 / (fp * N);

P = P(1:floor(N / 2) +1);
P(2:ceil(N/2)) = 2 * P(2 : ceil(N/2));

f = (0:floor(N/2))' * fp / N;

% przebieg czasowy dla sygnału gitary
figure(1);
plot(t, x);
xlabel('Czas [s]');
ylabel('Amplituda');
title('Przebieg czasowy dla sygnału gitary');
grid on;

% przebieg gęstości widmowej dla sygnału gitary
figure(2);
plot(f, 10 * log10(P + eps));
xlabel('Częstotliwość, Hz ');
ylabel('Gęstość widmowa mocy, dB/Hz');
title('Gęstość widmowa mocy sygnału gitary');
grid on;

%Kwantyzacja

bity = 4;
poziom = 2 ^ bity;
q = 2 / poziom ;

indeks = floor((sygnal + 1) / q);
indeks = min(max(indeks, 0), poziom - 1);
sygnalKwantyzowany = (indeks + 0.5) * q - 1;

%porównanie na wykresie

figure(3);
plot(t, sygnal, 'b--', 'LineWidth', 2);
hold on;
stairs(t, sygnalKwantyzowany, 'r');
hold off;

xlim([0 0.5]);
ylim([-0.2 0.2]);
xlabel('Czas, s');
ylabel('Amplituda');
legend('Przed', 'Po kwantyzacji');
grid on;


% generowanie sygnału
[~, k] = max(P(2:end));
k = k+1;
f0 = f(k);
A = 2 * abs(X(k)) / N;
sinusoida = A * sin(2*pi*f0*t);
szuuuum = 0.02 * randn(size(t));

wynik = sinusoida + szuuuum;
figure(4);
plot(t, sygnal);
hold on;

plot(t, wynik);
xlim([0 0.05]);
ylim([-0.2 0.2]);
xlabel('Czas, s');
ylabel('Amplituda');
title('Sygnał sinusoidalny z szumem');
legend('Oryginalny', 'Wygenerowany');
grid on;
hold off;

