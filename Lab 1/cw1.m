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