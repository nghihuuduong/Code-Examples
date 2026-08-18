%   This cript is the test of Lee's frame
clear;  clc;

%%   geometrical data
%   length, cross-sectional height, cross-sectional width
L = 10;     h = 0.1;    b = 0.1;
%   moment of inertia, Young Modulusm and Poisson's ratio
I = b*h^3/12;    E = 1e6;     nu = 0.3;

%%   number of elements for one segment
% %   segment 1
% numElemSeg1 = 2;
% %   segment 2
% numElemSeg2 = 1;
% %   segment 3
% numElemSeg3 = 2;

%   segment 1
numElemSeg1 = 6;
%   segment 2
numElemSeg2 = 2;
%   segment 3
numElemSeg3 = 4;

%   number of elements
numElem = numElemSeg1 + numElemSeg2 + numElemSeg3;

%   NURBS representation of the beam axis of elements
elemIniAxis = cell(1, numElem);

for elem = 1:1:numElemSeg1
    elemIniAxis{elem} = nrbline([0, (elem - 1)/numElemSeg1*L, 0], [0, elem/numElemSeg1*L, 0]);
end

for elem = 1:1:numElemSeg2
    elemIniAxis{elem + numElemSeg1} = nrbline([(elem - 1)/numElemSeg2*0.2*L, 10, 0], [elem/numElemSeg2*0.2*L, 10, 0]);
end

for elem = 1:1:numElemSeg3
    elemIniAxis{elem + numElemSeg1 + numElemSeg2} = nrbline([(elem - 1)/numElemSeg3*0.8*L + 0.2*L, 10, 0], [elem/numElemSeg3*0.8*L + 0.2*L, 10, 0]);
end

for elem = 1:1:numElem
    elemIniAxis{elem} = nrbdegelev(elemIniAxis{elem}, 2);
end

%   Element objects
elemArray = cell(1, numElem);

for elem = 1:1:numElem
    elemArray{elem} = Element(elem, elemIniAxis{elem}, h, b, E, nu, zeros(3, 1));
end

%   connectivity array
connectArray = zeros(numElem, 16);
connectArray(1, :) = 1:16;
for elem = 2:1:numElem
    connectArray(elem, :) = connectArray(elem - 1, end - 3):(connectArray(elem - 1, end - 3) + 16 - 1);
end

%   number of DOFs
numDOF = connectArray(end, end);

%   boundary array
boundArray = [1, 2, 4, numDOF - 3, numDOF - 2, numDOF - 1];
for elem = 1:1:numElem
    boundArray = cat(2, boundArray, connectArray(elem, end));
end

boundArrayTmp = boundArray;
for elem = 1:1:numElem
    boundArrayTmp = cat(2, boundArrayTmp, connectArray(elem, [8, 12]));
end 

%   free DOFs & freeDOFTmp
freeDOF = 1:1:numDOF;
freeDOF(boundArray) = [];
freeDOFTmp = 1:numDOF;
freeDOFTmp(boundArrayTmp) = [];

%   external force vector
F = zeros(numDOF, 1);
F(connectArray(numElemSeg1 + numElemSeg2, end - 2)) = -40*E*I/L^2;

%%   main loop uses the Generalized Displacement Control (GDC) algorithm
%   tolerance
tol = 1e-4;
%   load step
numLoadStep = 266;
% numLoadStep = 343;
% numLoadStep = 525;
% numLoadStep = 600;
% numLoadStep = 774;
% numLoadStep = 860;

%   maximum number of iteration
maxIter = 500;
%   inital increment load factor
loadIncreFac0 = 0.2;
%   reference force vector
PRef = 0.4*F/norm(F);

%   the modified reference force vector, and external force vector
PRefModified = zeros(size(PRef));
PExt = zeros(size(PRef));

%   the load increment factor
loadIncreFac = loadIncreFac0;
signLoadIncre = sign(loadIncreFac);

%   initialize the primary and secondary variables
ForceNorm = 0;      uYNorm = 0;     uXNorm = 0;

%   initialize the video of deformed motion of the beam
video = VideoWriter('L-shapeFramePCNormDisPinClamp');
video.FrameRate = 10;
open(video);

for step = 1:1:numLoadStep
    %   reset the iteration indicator
    iter = 1;
    %   stiffness matrix
    K = zeros(numDOF, numDOF);

    for elem = 1:1:numElem
        K(connectArray(elem, :), connectArray(elem, :)) = K(connectArray(elem, :), connectArray(elem, :)) + elemArray{elem}.getElemK;
    end
    
    %   modify the matrix K, vector Pref
    PRefModified = PRef;
    
    %  displacement increment due to reference force vector
    priVarIncreRef = zeros(numDOF, 1);
    
    if (iter == 1) && (step == 1)
        priVarIncreRef(freeDOFTmp) = K(freeDOFTmp, freeDOFTmp)\PRefModified(freeDOFTmp);
    else
        priVarIncreRef(freeDOF) = K(freeDOF, freeDOF)\PRefModified(freeDOF);
    end

    %   save the primary variable increment due to reference force vector at the first iteration of first increment step
    if step == 1
        priVarIncreRefIni = priVarIncreRef;
    end
    
    %   determine the GSP
    if step == 1
        GSP = 1;     
        priVarIncreRefPre = priVarIncreRef;
    else
        GSP = ((priVarIncreRefIni')*(priVarIncreRefIni))/((priVarIncreRefPre')*(priVarIncreRef));
    end
    
    %   temporary save the primary variable increment due to reference force vector at the first iteration of current increment step
    priVarIncreRefTemp = priVarIncreRef;
    
    %   determine the load increment factor
    loadIncreFac = signLoadIncre*(loadIncreFac0*sqrt(abs(GSP)));

    if sign(GSP) == -1
        loadIncreFac = -loadIncreFac;
    end
    
    %   save the sign of the load increment factor at the first iteration of the current increment step which will be used to dertermine
    %   the sign of the load increment factor at the first iteration of the next increment step
    signLoadIncre = sign(loadIncreFac);
    
    %   determine the primary variable increment
    priVarIncre = loadIncreFac*priVarIncreRef;
    
    %   determine the external load vector
    PExt = PExt + loadIncreFac*PRef;
    
    %   update the Element objects
    for elem = 1:1:numElem
        elemArray{elem}.updateElem(priVarIncre(connectArray(elem, :)));
    end
    
    %   internal force vector
    IF = zeros(numDOF, 1);

    for elem = 1:1:numElem
        IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
    end
    
    %   determine the residual force vector
    Res = PExt - IF;
    
    %   determine the error
    if step == 1
        errorRes = norm(Res(freeDOFTmp));
    else
        errorRes = norm(Res(freeDOF));
    end
    
    while (errorRes > tol) && (iter <= maxIter)
        %   set the iteration indicator
        iter = iter + 1;
        
        %   stiffness matrix
        K = zeros(numDOF, numDOF);

        for elem = 1:1:numElem
            K(connectArray(elem, :), connectArray(elem, :)) = K(connectArray(elem, :), connectArray(elem, :)) + elemArray{elem}.getElemK;
        end
        
        %   modify the matrix K, vector Pref, and vector R
        PRefModified = PRef;

        %   determine the displacement increment due to reference force vector
        priVarIncreRef = zeros(numDOF, 1);
        
        priVarIncreRef(freeDOF) = K(freeDOF, freeDOF)\PRefModified(freeDOF);
        
        %   determine the displacement increment due to residual force vector
        priVarIncreRes = zeros(numDOF, 1);
                
        priVarIncreRes(freeDOF) = K(freeDOF, freeDOF)\Res(freeDOF);
        
        %   determine the load increment factor
        loadIncreFac = -((priVarIncreRefPre')*(priVarIncreRes))/((priVarIncreRefPre')*(priVarIncreRef));
        
        %   determine the primary variable increment
        priVarIncre = loadIncreFac*priVarIncreRef + priVarIncreRes;
        
        %   determine the external load vector increment
        PExt = PExt + loadIncreFac*PRef;
    
        %   update the Element objects
        for elem = 1:1:numElem
            elemArray{elem}.updateElem(priVarIncre(connectArray(elem, :)));
        end

        %   internal force vector
        IF = zeros(numDOF, 1);

        for elem = 1:1:numElem
            IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
        end
        
        %   determine the residual force vector
        Res = PExt - IF;

        %   determine the error
        errorRes = norm(Res(freeDOF));
    end

    if iter > maxIter
        error('Maximum iteration allowed is reached. Solution is not convergence');
    end

    %   save the primary variable increment due to reference force vector at the first iteration of the current step which will be used
    %   as the previous primary variable increment due to reference force vector in the next step
    priVarIncreRefPre = priVarIncreRefTemp;
    
    %   visualize the results of hinged circular arch
    if step == 1
%         load('L-shapeFramePC_ReferenceSolution.mat');
        
        fig1 = figure;
        
        fig2 = figure;
        
%         figure(fig1);
        
%         plot(uxNorm, FNorm);
        
        hold on;
        
%         plot(uyNorm, FNorm);
        
        plot(0, 0, 'or');
        
        plot(0, 0, '*b');
    end
    
    P = -PExt(connectArray(numElemSeg1 + numElemSeg2, end - 2));
    
    xNorm = (nrbeval(elemArray{numElemSeg1 + numElemSeg2}.elemDefAxis, 1) - nrbeval(elemArray{numElemSeg1 + numElemSeg2}.elemIniAxis, 1))/L;
    
    ForceNorm = cat(1, ForceNorm, P*L^2/(E*I));
    
    uXNorm = cat(1, uXNorm, xNorm(1));
    
    uYNorm = cat(1, uYNorm, -xNorm(2));
    
    figure(fig1);
    
    hold on;
     
    plot(uXNorm(step + 1), ForceNorm(step + 1), 'or');
    
    plot(uYNorm(step + 1), ForceNorm(step + 1), '*b');
    
    hold off;
    
    %   plot the deformed beam axis
    figure(fig2);
    
    nrbctrlplot(elemArray{1}.elemDefAxis);
    
    hold on;
    
    for elem = 2:1:numElem
        nrbctrlplot(elemArray{elem}.elemDefAxis);
    end
    
    hold off;
    
    pause(0.001)
    frame = getframe(gcf);
    writeVideo(video, frame);
    
    step
    iter
end

%   unified beam axis
iniAxis = nrbline([0, 0, 0], [0, 0, 0]);

%   knot insertion
kntIns = linspace(0, 1, numElem + 1);

kntIns(1) = [];

kntIns(end) = [];

iniAxis = nrbkntins(iniAxis, kntIns);

%   degree elevation
iniAxis = nrbdegelev(iniAxis, 2);

defAxis = iniAxis;

%   unify the control points
index = [1, 2, 3, 4];

for elem = 1:1:numElem
    iniAxis.coefs(:, index) = elemArray{elem}.elemIniAxis.coefs;
    
    defAxis.coefs(:, index) = elemArray{elem}.elemDefAxis.coefs;
    
    %   update the index for the next element
    index = index + 3;
end

close(video); 

%% PLOT THE EXACT AND CURRENT BEAM CONFIGURATIONS
 uxyNormDef = []; 
s = linspace(0, L, 100);     
for i = 1:1:100

    uxyNormDef = cat(2, uxyNormDef, nrbeval(defAxis, s(i)/L));
end 

fig3 = figure;
figure(fig3);
hold on
plot(uxyNormDef(1, :), uxyNormDef(2, :));
hold off

uxyNormDef = uxyNormDef';
