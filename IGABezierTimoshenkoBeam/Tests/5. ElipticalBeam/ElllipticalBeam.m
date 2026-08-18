%   This script is the test of a elliptical beam subjected to a concentrated force at the apex
clear;  clc;

%%   specify the cross-sectional dimension, and material properties
%   radius of gyration, thickness, width, moment of inertia
r = 1;      thickness = sqrt(12)*r;     width = thickness;      I = width*thickness^3/12;
%   Young's modulus, and Poisson's ratio
E = 1e6;    nu = 0.3;
%   arch length, rise of the elip
L = 100*r;      f = 0.1*L;
%   number of elements
numElem = 30;
%   geometry of the elip
a = L;      b = 0.2*L/(2 - sqrt(3));
ClampPointX = a*sqrt(1 - (b - f)^2/b^2);
%   applied tip load
P = 30*E*I/L^2;

%%   determine the NURBS representation of the first segment
%   determine the anitial axis of the elements
elemIniAxis = cell(1, numElem);
for elem = 1:1:numElem
    firstEndX = ClampPointX - ClampPointX*2*(elem - 1)/numElem;
    lastEndX = ClampPointX - ClampPointX*2*elem/numElem;
    
    firstEndY = b*sqrt(1 - firstEndX^2/a^2);
    lastEndY = b*sqrt(1 - lastEndX^2/a^2);
    elemIniAxis{elem} = nrbline([firstEndX, firstEndY, 0], [lastEndX, lastEndY, 0]);
    elemIniAxis{elem} = nrbdegelev(elemIniAxis{elem}, 2);
end
elemArray = cell(1, numElem);
for elem = 1:numElem
    elemArray{elem} = Element(1, elemIniAxis{elem}, thickness, width, E, nu, zeros(3, 1));
end
%   connectivity array
connectArray = zeros(numElem, 16);
connectArray(1, :) = 1:16;
for elem = 2:1:numElem
    connectArray(elem, :) = connectArray(elem - 1, end - 3):(connectArray(elem - 1, end - 3) + 16 - 1);
end
%   number of DOFs
numDOF = connectArray(end, end);
%   boundary array & boundArrayTmp
boundArray = [1, 2, 3, 4, numDOF - 3, numDOF - 2];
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
%   determine the force vector
F = zeros(numDOF, 1);
F(numDOF/2) = -P;

%%   main loop uses the Generalized Displacement Control (GDC) to solve the finite element equation
%   minimum tolerance, maximum iteration, number of load step
tol = 1e-4;  maxIter = 500;   numLoadStep = 261;
%   inital increment load factor
loadIncreFac0 = 0.05*P;
%   determine the reference force vector
PRef = F/norm(F);
%   determine the modified reference force vector, and external force vector
PRefModified = zeros(size(PRef));
PExt = zeros(size(PRef));
%   determine the load increment factor
loadIncreFac = loadIncreFac0;
signLoadIncre = sign(loadIncreFac);
%   initialize the primary and secondary variables
priVar = zeros(numDOF, 1);  loadIncreFacCum = 0;    solution = [];      ForceNorm = [];     uYNorm = [];        uXNorm = [];

for step = 1:1:numLoadStep
    %   reset the iteration indicator
    iter = 1;
    %   initialize the primary variable increment
    priVarIncreRef = zeros(numDOF, 1);
    priVarIncreRes = zeros(numDOF, 1);
    %   determine the matrix K
    K = zeros(numDOF, numDOF);
    for elem = 1:1:numElem
        elemArray{elem}.getElemK;
        K(connectArray(elem, :), connectArray(elem, :)) = K(connectArray(elem, :), connectArray(elem, :)) + elemArray{elem}.getElemK;
    end
    %   modify the matrix K, vector Pref
    PRefModified = PRef;
    %   determine the displacement increment due to reference force vector
    if step == 1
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
    loadIncreFacCum = loadIncreFacCum + loadIncreFac;
    %   save the sign of the load increment factor at the first iteration of the current increment step which will be used to dertermine the sign of the load increment factor at the first iteration of the next increment step
    signLoadIncre = sign(loadIncreFac);
    %   determine the primary variable increment
    priVarIncre = loadIncreFac*priVarIncreRef;
    priVar = priVar + priVarIncre;
    %   determine the external load vector
    PExt = PExt + loadIncreFac*PRef;
    %   update the IGABeam objects
    for elem = 1:1:numElem
        elemArray{elem}.updateElem(priVarIncre(connectArray(elem, :)));
    end
    %   determine the vector of internal force
    IF = zeros(numDOF, 1);
    for elem = 1:1:numElem
        IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
    end
    %   determine the residual force vector
    Res = PExt - IF;
    %   determine the error
    if step == 1
        err = norm(Res(freeDOFTmp));
    else
        err = norm(Res(freeDOF));
    end

    while (err > tol) && (iter <= maxIter)
        %   set the iteration indicator
        iter = iter + 1;
        %   determine the matrix K
        K = zeros(numDOF, numDOF);
        for elem = 1:1:numElem
            K(connectArray(elem, :), connectArray(elem, :)) = K(connectArray(elem, :), connectArray(elem, :)) + elemArray{elem}.getElemK;
        end
        %   modify the matrix K, vector Pref, and vector R
        PRefModified = PRef;
        %   determine the displacement increment due to reference force vector
        priVarIncreRef(freeDOF) = K(freeDOF, freeDOF)\PRefModified(freeDOF);
        %   determine the displacement increment due to residual force vector
        priVarIncreRes(freeDOF) = K(freeDOF, freeDOF)\Res(freeDOF);
        %   determine the load increment factor
        loadIncreFac = -((priVarIncreRefPre')*(priVarIncreRes))/((priVarIncreRefPre')*(priVarIncreRef));
        loadIncreFacCum = loadIncreFacCum + loadIncreFac;
        %   determine the primary variable increment
        priVarIncre = loadIncreFac*priVarIncreRef + priVarIncreRes;
        priVar = priVar + priVarIncre;
        %   determine the external load vector increment
        PExt = PExt + loadIncreFac*PRef;
        %   update the IGABeam objects
        for elem = 1:1:numElem
            elemArray{elem}.updateElem(priVarIncre(connectArray(elem, :)));
        end
        %   determine the vector of internal force
        IF = zeros(numDOF, 1);
        for elem = 1:1:numElem
            IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
        end
        %   determine the residual force vector
        Res = PExt - IF;
        %   determine the error
        err = norm(Res(freeDOF));
    end
    if iter > maxIter
        error('Maximum iteration allowed is reached. Solution is not convergence');
    end
    %   save the primary variable increment due to reference force vector at the first iteration of the current step which will be used as the previous primary variable increment due to reference force vector in the next step
    priVarIncreRefPre = priVarIncreRefTemp;
    %   save the solution
    solution = cat(2, solution, priVar);

    %% VISUALIZE THE NUMERICAL RESULTS
    if step ==1      
       fig1A = figure;  fig1B = figure; fig2 = figure;    fig3 = figure;

        load('EllipticalBeam_MarcSolution.mat');
        figure(fig1A);
        plot(uxNorm, FNorm);
        hold on;
        plot(0, 0, 'or');
        hold off;
        
        figure(fig1B);
        plot(uyNorm, FNorm);
        hold on;
        plot(0, 0, '*b');
        hold off;
    end

    %   visualize the numerical results
    ForceNorm = cat(1, ForceNorm, loadIncreFacCum*L^2/(E*I)); 
    uY = (nrbeval(elemArray{numElem/2}.elemDefAxis, 1) - nrbeval(elemArray{numElem/2}.elemIniAxis, 1)); 
    uXNorm = cat(1, uXNorm, uY(1)/f);
    uYNorm = cat(1, uYNorm, uY(2)/f);

    figure(fig1A);
    hold on;
    plot(uXNorm(step), ForceNorm(step), 'or');
    hold off;
    figure(fig1B) 
    hold on;
    plot(uYNorm(step), ForceNorm(step), '*b');
    hold off;

    %   plot the deformed beam axis
    figure(fig2);
    nrbctrlplot(elemArray{1}.elemDefAxis);
    hold on;
    for elem = 2:1:numElem
        nrbctrlplot(elemArray{elem}.elemDefAxis);
    end
    hold off;
    if step == 1
    fig3 = figure;
    end
step
iter
end

%   UNIFY THE BEAM AXIS
iniAxis = nrbline([0, 0, 0], [0, 0, 0]);
%   knot insertion
kntIns = linspace(0, 1, numElem + 1);
kntIns(1) = [];     kntIns(end) = [];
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

% DEFORMED CONFIGURATION
xyDef = [];        s = linspace(0, 1, 100);
for i = 1:1:100
    xyDef = cat(1, xyDef, nrbeval(defAxis, s(i))');
end 
fig4 = figure;
figure(fig4);
hold on
    plot(xyDef(:, 1), xyDef(:, 2));
hold off

% Unify Load-Displacement solutions
NormLoadDisp = [uXNorm, ForceNorm, uYNorm, ForceNorm];

save('ElipticalBeam', 'r', 'width', 'thickness', 'E', 'L', 'f', 'numElem', 'freeDOF', 'numLoadStep', 'iniAxis', 'defAxis', 'xyDef', 'NormLoadDisp');