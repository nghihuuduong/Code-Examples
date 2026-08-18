%   N. H. Duong, Sep 16, 2021. This script contains the analytical solutions of the Olympic Square Frame subjected to tip moment
clear;  clc; % x = int(cos(phi)dS);  y = int(sin(phi)dS);
syms s

% determine the parameters of the problem
E = 10^6;       L = 40;       h = L/400;
b = 0.1;      I = b*h^3/12;        M = 0*2*pi*E*I/(0.25*L);
phi0 = -(sign(s - L/4) + abs(sign(s - L/4)))*pi/4 - (sign(s - L/2) + abs(sign(s - L/2)))*pi/4 - (sign(s - 3*L/4) + abs(sign(s - 3*L/4)))*pi/4;
% k function of the cantilever beam subjected by tip moment and uniform moment
k = M/(E*I);
phi = int(k, s, 0, s) + phi0;

x = int(cos(phi), s, 0, s);
y = int(sin(phi), s, 0, s);

matlabFunction(x, 'File', 'SquareFrameTipMoment_AnalyticalX');
matlabFunction(y, 'File', 'SquareFrameTipMoment_AnalyticalY');

% plot the deformed configuration
xExact = [];		yExact = [];
s = linspace(0, L, 1000);

for i = 1:1:1000 
    xExact = cat(1, xExact, (SquareFrameTipMoment_AnalyticalX(s(i))));
    yExact = cat(1, yExact, (SquareFrameTipMoment_AnalyticalY(s(i))));
end  
 plot(xExact, yExact);
 xyExact = zeros(length(xExact), 5);
 xyExact(:, 1) = xExact;
 xyExact(1:251, 2) = yExact(1:251);
 xyExact(250:501, 3) = yExact(250:501);
 xyExact(501:751, 4) = yExact(501:751);
 xyExact(751:1000, 5) = yExact(751:1000);
 
 
%% ANALYTICAL NORMALIZED LOAD-DISPLACEMENT SOLUTION OF THE LAST END
% clear;  clc;
% syms s M
% % determine the parameters of the problem
% E = 10^6;    L = 40;    b = 0.1;   h = 0.1;
% I = b*h^3/12;        
% phi0 = -(sign(s - L/4) + abs(sign(s - L/4)))*pi/4 - (sign(s - L/2) + abs(sign(s - L/2)))*pi/4 - (sign(s - 3*L/4) + abs(sign(s - 3*L/4)))*pi/4;
% % k function of the cantilever beam subjected by tip moment and uniform moment
% k = M/(E*I);
% phi = int(k, s, 0, s) + phi0;
% 
% U = int(cos(phi), s, 0, L);
% V = int(sin(phi), s, 0, L);
% 
% matlabFunction(U, 'File', 'SquareFrameTipMoment_AnalyticalU');
% matlabFunction(V, 'File', 'SquareFrameTipMoment_AnalyticalV');
% 
% % plot the normalized displacement of the last end
% M = linspace(0.0001, 2*pi*E*I/(0.25*L), 101);
% 
% FNorm = linspace(0.0001, 1, 101);
% uxNorm = []; uyNorm = [];
% 
% for i = 1:1:101 
%     uxNorm = cat(2, uxNorm, SquareFrameTipMoment_AnalyticalU(M(i))/(0.25*L));
%     uyNorm = cat(2, uyNorm, SquareFrameTipMoment_AnalyticalV(M(i))/(0.25*L));
% end 
%  
%  hold on 
%  
%  plot(uxNorm, FNorm); 
%  plot(uyNorm, FNorm);
%    
% save('SquareFrameTipMoment_AnalyticalSolution', 'FNorm', 'uxNorm', 'uyNorm');