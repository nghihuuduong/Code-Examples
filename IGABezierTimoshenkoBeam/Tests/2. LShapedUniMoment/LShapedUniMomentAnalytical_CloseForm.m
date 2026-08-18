%   N. H. Duong, Sep 16, 2021. This script contains the analytical solutions of the Olympic Square Frame subjected to tip moment

% %% Determine the ananlytical deformed configuration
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
 
% Determine the analytical curves of normalized load-displacements
clear;  clc;
syms s m L E I
% determine the parameters of the problem
L = 20; 

phi0 = -(sign(s - L/2) + abs(sign(s - L/2)))*pi/4;

k = 0.5*(sign(L/2 - s) + abs(sign(L/2 - s)))*(0.5*m*L)/(E*I) + 0.5*(sign(s - L/2) + abs(sign(s - L/2)))*(m*(L - s))/(E*I);
phi = int(k, s, 0, s) + phi0;

U = int(cos(phi), s, 0, L) - 10;
V = int(sin(phi), s, 0, L)  + 10;

matlabFunction(U, 'File', 'LShapedUniMoment_AnalyticalU');
matlabFunction(V, 'File', 'LShapedUniMoment_AnalyticalV');

% % plot the normalized displacement of the last end
% m = linspace(0.0001, -4*pi*E*I/(0.5*L)^2, 101);
% 
% FNorm = linspace(0.0001, 1, 101);
% uxNorm = [];        uyNorm = [];
% 
% for i = 1:1:101 
%     uxNorm = cat(2, uxNorm, LShapedUniMoment_AnalyticalU(m(i))/(0.5*L));
%     uyNorm = cat(2, uyNorm, LShapedUniMoment_AnalyticalV(m(i))/(0.5*L));
% end 
%  
%  hold on 
%  plot(uxNorm, FNorm); 
%  plot(uyNorm, FNorm);
%  
%  save('LShapedUniMoment_AnalyticalSolution', 'FNorm', 'uxNorm', 'uyNorm');