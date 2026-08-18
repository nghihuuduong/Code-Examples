%   N. H. Duong, Sep 16, 2021. This script contains the analytical solutions of the Olympic Square Frame subjected to tip moment

%% Determine the ananlytical deformed configuration
% clear;  clc; % x = int(cos(phi)dS);  y = int(sin(phi)dS);
% syms s
% % determine the parameters of the problem
% E = 10^6;       L = 20;       h = 0.1;          b = 0.1;      
% I = b*h^3/12;        m = -4*pi*E*I/(0.5*L)^2;
% phi0 = -(sign(s - L/2) + abs(sign(s - L/2)))*pi/4;
% k = 0.5*(sign(L/2 - s) + abs(sign(L/2 - s)))*(0.5*m*L)/(E*I) + 0.5*(sign(s - L/2) + abs(sign(s - L/2)))*(m*(L - s))/(E*I);
% 
% phi = int(k, s, 0, s) + phi0;
% 
% x = int(cos(phi), s, 0, s);
% y = int(sin(phi), s, 0, s);
% 
% matlabFunction(x, 'File', 'LShapedUniMoment_AnalyticalX');
% matlabFunction(y, 'File', 'LShapedUniMoment_AnalyticalY');
% 
% % plot the exact deformed configuration
% xExact = [];		yExact = [];
% s = linspace(0, L, 1000);
% 
% for i = 1:1:1000 
%     xExact = cat(1, xExact, (LShapedUniMoment_AnalyticalX(s(i))));
%     yExact = cat(1, yExact, (LShapedUniMoment_AnalyticalY(s(i))));
% end  
%  plot(xExact, yExact);
%  uxyNorm = [xExact yExact];
 
%% Determine the analytical curves of normalized load-displacements
clear;  clc;
syms s m
% determine the parameters of the problem
E = 10^6;       L = 20;       b = 0.1;      h = 0.1;        I = b*h^3/12;

phi0 = -(sign(s - L/2) + abs(sign(s - L/2)))*pi/4;

k = 0.5*(sign(L/2 - s) + abs(sign(L/2 - s)))*(0.5*m*L)/(E*I) + 0.5*(sign(s - L/2) + abs(sign(s - L/2)))*(m*(L - s))/(E*I);
phi = int(k, s, 0, s) + phi0;

U = int(cos(phi), s, 0, L) - 10;
V = int(sin(phi), s, 0, L)  + 10;

matlabFunction(U, 'File', 'LShapedUniMoment_AnalyticalU');
matlabFunction(V, 'File', 'LShapedUniMoment_AnalyticalV');

% plot the normalized displacement of the last end
m = linspace(0.0001, -4*pi*E*I/(0.5*L)^2, 101);

FNorm = linspace(0.0001, 1, 101);
uxNorm = [];        uyNorm = [];

for i = 1:1:101 
    uxNorm = cat(2, uxNorm, LShapedUniMoment_AnalyticalU(m(i))/(0.5*L));
    uyNorm = cat(2, uyNorm, LShapedUniMoment_AnalyticalV(m(i))/(0.5*L));
end 
 
 hold on 
 plot(uxNorm, FNorm); 
 plot(uyNorm, FNorm);
%  
%  save('LShapedUniMoment_AnalyticalSolution', 'FNorm', 'uxNorm', 'uyNorm');


%% CLOSED FORM
% clear;  clc;
syms s m
E = 10^6;       L = 10;      b = 0.1;       h = 0.1;    I = b*h^3/12; 

w = m*L^2/(E*I);
phi1 = m*(L*s - 0.5*s^2)/(E*I) + w;
phi2 = m*(2*L*s - 0.5*s^2)/(E*I) - w/2;

normU1 = sin(w)/w - 1 + (1/L)*int(sin(phi1), s, 0, L);
normV1 = (1 - cos(w))/w + 1 -(1/L)*int(cos(phi1),s, 0, L);

normU2 = sin(w)/w - 1 + (1/L)*int(sin(phi2), s, L, 2*L);
normV2 = (1 - cos(w))/w + 1 -(1/L)*int(cos(phi2),s, L, 2*L);

matlabFunction(normU1, 'File', 'ClosedFormNormU1');
matlabFunction(normV1, 'File', 'ClosedFormNormV1');

matlabFunction(normU2, 'File', 'ClosedFormNormU2');
matlabFunction(normV2, 'File', 'ClosedFormNormV2');

m = linspace(0.0001, -4*pi*E*I/L^2, 101);
FNorm = linspace(0.0001, 1, 101);
uxNorm1 = [];        uyNorm1 = [];
uxNorm2 = [];        uyNorm2 = [];

for i = 1:1:101 
    uxNorm1 = cat(2, uxNorm1, ClosedFormNormU1(m(i)));
    uyNorm1 = cat(2, uyNorm1, ClosedFormNormV1(m(i)));
    uxNorm2 = cat(2, uxNorm2, ClosedFormNormU2(m(i)));
    uyNorm2 = cat(2, uyNorm2, ClosedFormNormV2(m(i)));
end 
 
 hold on 
 plot(uxNorm1, FNorm); 
 plot(uyNorm1, FNorm);
 plot(uxNorm2, FNorm); 
 plot(uyNorm2, FNorm);