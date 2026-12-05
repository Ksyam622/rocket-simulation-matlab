%% DAY 2: point-mass vertical ascent (h, V) with gravity + drag
% Save as day2_ascent.m, then Run. Needs MATLAB R2016b+ (local functions in script).
clear; clc; close all;

P = params();

% ---- Phase 1: burn (0 to tburn) ----
opts1 = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.1);
[t1, y1] = ode45(@(t,y) dyn(t,y,P,true), [0 P.tburn], [0; 0], opts1);

% ---- Phase 2: coast (thrust = 0) until apogee (V = 0) ----
opts2 = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.5,'Events',@apogee_event);
[t2, y2] = ode45(@(t,y) dyn(t,y,P,false), [P.tburn 600], y1(end,:)', opts2);

t = [t1; t2];  h = [y1(:,1); y2(:,1)];  V = [y1(:,2); y2(:,2)];

% ---- Post-process: q, Mach ----
n = numel(t);
q = zeros(n,1); M = q;
for k = 1:n
    [rho, a] = std_atmosphere(h(k));
    q(k) = 0.5 * rho * V(k)^2;
    M(k) = V(k) / a;
end
[qmax, kq] = max(q);

fprintf('--- Day 2 results ---\n');
fprintf('Burnout : t=%.0f s, h=%.1f km, V=%.0f m/s\n', P.tburn, y1(end,1)/1e3, y1(end,2));
fprintf('Max-Q   : %.1f kPa at t=%.1f s, h=%.1f km, Mach %.2f\n', qmax/1e3, t(kq), h(kq)/1e3, M(kq));
fprintf('Apogee  : %.1f km at t=%.0f s\n', h(end)/1e3, t(end));

figure;
subplot(4,1,1); plot(t, h/1e3);  grid on; ylabel('h [km]');
subplot(4,1,2); plot(t, V);      grid on; ylabel('V [m/s]');
subplot(4,1,3); plot(t, q/1e3);  grid on; ylabel('q [kPa]');
subplot(4,1,4); plot(t, M);      grid on; ylabel('Mach'); xlabel('Time [s]');

%% ---------------- local functions (keep at END) ----------------
function P = params()
P.g0 = 9.80665;  P.Re = 6371000;
P.m0 = 20000;  P.T = 400e3;  P.Isp = 280;  P.tburn = 80;
P.mdot = P.T / (P.Isp * P.g0);
P.d = 1.7;  P.S = pi * P.d^2 / 4;
P.Cd = 0.3;                 % constant for now, Cd(Mach) table comes later
end

function dy = dyn(t, y, P, burning)
h = max(y(1), 0);  V = y(2);
m = P.m0 - P.mdot * min(t, P.tburn);        % mass decreases while burning
if burning, T = P.T; else, T = 0; end
rho = std_atmosphere(h);
D = 0.5 * rho * V * abs(V) * P.S * P.Cd;    % drag always opposes velocity
g = P.g0 * (P.Re / (P.Re + h))^2;
dy = [ V;                                   % h_dot = V
    (T - D)/m - g ];                     % V_dot
end

function [value, isterminal, direction] = apogee_event(~, y)
value = y(2);  isterminal = 1;  direction = -1;   % stop when V crosses zero going down
end

function [rho, a, p, T] = std_atmosphere(h)
g0 = 9.80665;  R = 287.058;  gamma = 1.4;  r0 = 6356766;
h = max(h, 0);
H = r0 * h / (r0 + h);
Hb = [0 11000 20000 32000 47000 51000 71000 84852];
Lb = [-0.0065 0 0.001 0.0028 0 -0.0028 -0.002];
Tb = [288.15 216.65 216.65 228.65 270.65 270.65 214.65];
Pb = [101325 22632.06 5474.889 868.0187 110.9063 66.93887 3.956420];
Hc = min(H, Hb(end));
i  = find(Hc >= Hb, 1, 'last');
i  = min(i, numel(Lb));
if Lb(i) ~= 0
    T = Tb(i) + Lb(i) * (Hc - Hb(i));
    p = Pb(i) * (Tb(i) / T) ^ (g0 / (Lb(i) * R));
else
    T = Tb(i);
    p = Pb(i) * exp(-g0 * (Hc - Hb(i)) / (R * Tb(i)));
end
if H > Hb(end)
    p = p * exp(-(H - Hb(end)) / 6000);
end
rho = p / (R * T);
a   = sqrt(gamma * R * T);
end