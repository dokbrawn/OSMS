clear; clc; close all;

num = 1;
N = 31;
use_corrected = false;
if use_corrected
    fprintf('Mode: corrected Gold pair\n');
else
    fprintf('Mode: Fig. 4.5\n');
end

x0 = dec2bin(num, 5) - '0';
y0 = dec2bin(num + 7, 5) - '0';

g1 = gold_seq(x0, y0, N, use_corrected);
s1 = 2 * g1 - 1;

fprintf('x = %s, y = %s\n', sprintf('%d', x0), sprintf('%d', y0));
fprintf('Gold sequence 1: %s\n\n', sprintf('%d', g1));

fprintf('Shift | Sequence%s | Autocorrelation\n', repmat(' ', 1, N - 8));
ac = zeros(1, N);
for k = 0:N-1
    sh = circshift(s1, k);
    c = sum(s1 .* sh);
    ac(k + 1) = c / N;
    fprintf('%5d | %s | %d/%d = %.4f\n', k, sprintf('%d', (sh + 1) / 2), c, N, c / N);
end

x1 = dec2bin(num + 1, 5) - '0';
y1 = dec2bin(num + 7 - 5, 5) - '0';

g2 = gold_seq(x1, y1, N, use_corrected);
s2 = 2 * g2 - 1;

fprintf('\nx = %s, y = %s\n', sprintf('%d', x1), sprintf('%d', y1));
fprintf('Gold sequence 2: %s\n\n', sprintf('%d', g2));

cc = sum(s1 .* s2);
fprintf('Cross-correlation: %d/%d = %.4f\n', cc, N, cc / N);

[xc, lags] = xcorr(s1, s1);
[xcx, lagsx] = xcorr(s1, s2);
acf = autocorr(s1, 'NumLags', N - 1);

fprintf('\nxcorr autocorrelation at lag 0: %d/%d = %.4f\n', xc(lags == 0), N, xc(lags == 0) / N);
fprintf('autocorr at lag 0: %.4f\n', acf(1));
fprintf('xcorr cross-correlation at lag 0: %d/%d = %.4f\n', xcx(lagsx == 0), N, xcx(lagsx == 0) / N);

figure;
stem(lags, xc / N, 'filled');
grid on;
xlabel('lag');
ylabel('R(lag)');
title('Autocorrelation of Gold sequence (xcorr)');

figure;
stem(0:N-1, ac, 'filled');
grid on;
xlabel('lag');
ylabel('R(lag)');
title('Circular autocorrelation of Gold sequence');

figure;
stem(0:N-1, acf, 'filled');
grid on;
xlabel('lag');
ylabel('R(lag)');
title('Autocorrelation of Gold sequence (autocorr)');

figure;
stem(lagsx, xcx / N, 'filled');
grid on;
xlabel('lag');
ylabel('R(lag)');
title('Cross-correlation of Gold sequences (xcorr)');

function out = gold_seq(x, y, n, use_corrected)
    out = zeros(1, n);
    for i = 1:n
        out(i) = xor(x(5), y(5));
        if use_corrected
            fx = mod(sum(x([1 3 4 5])), 2);
        else
            fx = xor(x(4), x(5));
        end
        fy = xor(y(2), y(5));
        x = [fx, x(1:4)];
        y = [fy, y(1:4)];
    end
end
