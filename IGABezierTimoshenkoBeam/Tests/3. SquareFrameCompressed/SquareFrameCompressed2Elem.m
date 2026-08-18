%   This script is a test of a compressed square frame
clear;  clc;
%%   SPECIFY THE GEOMETRY AND MATERIAL PROPERTIES
%   length, thickness, width
L = 10;     h = L/100;      b = L/100;
%   moment of inertia, Young's modulus, Poisson's ratio, and applied force
I = b*h^3/12;   E = 1e6;    nu = 0.3;   P = -4*E*I/L^2;
%   specify the vector of number of elements
numElemVector = 2;
%   initiate the relative error and freeDOF vectors
relativeError = [];     freeDOFVector = [];     orderOfConvergence = NaN;

for numE = 1:1:length(numElemVector)
    %%   DETERMINE THE NURB REPRESENTATION OF THE BEAM AXIS
    %   number of element
    numElem = numElemVector(numE);
    elemIniAxis = cell(1, numElem);
    %   1. vertical segment
    numElem1 = numElem/2;
    for elem = 1:1:numElem1
        elemIniAxis{elem} = nrbline([(elem - 1)/numElem1*L, 0, 0], [elem/numElem1*L, 0, 0]);
        elemIniAxis{elem} = nrbdegelev(elemIniAxis{elem}, 2);
    end
    %   2. horizontal segment
    numElem2 = numElem - numElem1;
    for elem = 1:1:numElem2
        elemIniAxis{numElem1 + elem} = nrbline([L, -(elem - 1)/numElem2*L, 0], [L, -elem/numElem2*L, 0]);
        elemIniAxis{numElem1 + elem} = nrbdegelev(elemIniAxis{numElem1 + elem}, 2);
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
    %   boundary array & boundArrayTmp
    boundArray = [1, 3, 4, numDOF - 2, numDOF - 1];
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

    %%   MAIN LOOP OF THE NEWTION-RAPHSON METHOD
    %   specify the tolerance, number of load step, maximum number of iteration
    tol = 1e-4;         numLoadStep = 200;         maxIter = 200;
    %   numerical results
    ForceNorm = 0;   uXNorm = 0;     uYNorm = 0;

    for step = 1:1:numLoadStep
        %   iteration indicator
        iter = 0;
        %   external force vector
        F = zeros(numDOF, 1);
        F(2, 1) = step/numLoadStep*P;
        %   internal force vector
        IF = zeros(numDOF, 1);
        for elem = 1:1:numElem
            IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
        end
        %   residual force vector
        Res = F - IF;
        %   error
        errorRes = norm(Res(freeDOF));
        
        while (errorRes > tol) && (iter <= maxIter)
            %   iteration indicator
            iter = iter + 1;
            %   stiffness matrix
            K = zeros(numDOF, numDOF);
            for elem = 1:1:numElem
                K(connectArray(elem, :), connectArray(elem, :)) = K(connectArray(elem, :), connectArray(elem, :)) + elemArray{elem}.getElemK;
            end
            %   increment of the unknowns
            priVarIncre = zeros(numDOF, 1);
            if (iter == 1) && (step == 1)
                priVarIncre(freeDOFTmp) = K(freeDOFTmp, freeDOFTmp)\Res(freeDOFTmp);
            else
                priVarIncre(freeDOF) = K(freeDOF, freeDOF)\Res(freeDOF);
            end
            %   update Element objects
            for elem = 1:1:numElem
                elemArray{elem}.updateElem(priVarIncre(connectArray(elem, :)));
            end
            %   internal force vector
            IF = zeros(numDOF, 1);
            for elem = 1:1:numElem
                IF(connectArray(elem, :)) = IF(connectArray(elem, :)) + elemArray{elem}.getElemIF;
            end
            %   residual force vector
            Res = F - IF;
            %   error
            if (iter == 1)
                errorRes = norm(Res(freeDOFTmp));
            else
                errorRes = norm(Res(freeDOF));
            end
        end
        
        if iter > maxIter
            error('Maximum iteration allowed is reached. The solution is not converged');
        end
        
        %%  VISUALIZAE THE RESULTS
        %   visualize the reference results
        if step == 1
            fig1 = figure;
            fig2 = figure;         
            load('SquareFrameCompressed_MattiassionSolution.mat');
            figure(fig1);
            plot(-uxNorm, FNorm);
            hold on;
            plot(uyNorm, FNorm);
            plot(0, 0, 'or');
            plot(0, 0, '*b');
            hold off;
        end

        %   displacement in the global coordinate system
        yNorm = 4*step/numLoadStep;
        uNorm = (nrbeval(elemArray{end}.elemDefAxis, 1) - nrbeval(elemArray{end}.elemIniAxis, 1))/L;
        vNorm = (nrbeval(elemArray{1}.elemDefAxis, 0) - nrbeval(elemArray{1}.elemIniAxis, 0))/L;

        ForceNorm = cat(1, ForceNorm, yNorm);
        uXNorm = cat(1, uXNorm, -uNorm(1));
        uYNorm = cat(1, uYNorm, vNorm(2));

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
        
        numE
        step
        iter
    end
    
    %%   UNIFY THE BEAM AXIS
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
        
    %% NUMERICAL ERROR
    %   load the reference solution
    load('SquareFrameCompressed_Reference.mat');
    %   non-repeated knot vector
    knot = unique(iniAxis.knots);
    %   number of Gauss points for one element
    numGauss = iniAxis.order;
    %   components of relative error
    num = 0;    den = 0;
    for i = 1:1:numElem
       %	Gauss points and associated weights
       [GP, GW] = GaussPoints(numGauss, knot(i), knot(i + 1));
       for j = 1:1:numGauss
            %    determne the tangent vector
            iniAxisDer1 = nrbderiv(iniAxis);
            [~, Tangent] = nrbdeval(iniAxis, iniAxisDer1, GP(j));
            %    points on beam axis
            pointAxis = nrbeval(defAxis, GP(j));
            pointAxisRef = nrbeval(defAxisRef, GP(j));
            %    determine the error components
            num = num + GW(j)*(pointAxis - pointAxisRef)'*(pointAxis - pointAxisRef)*norm(Tangent);
            den = den + GW(j)*(pointAxisRef'*pointAxisRef)*norm(Tangent);
       end
    end
    % deterine the relative error and freeDOF of the current test
    relativeError = cat(2, relativeError, sqrt(num/den));
    freeDOFVector = cat(2, freeDOFVector, length(freeDOF));
    
    %% Plot the reference and deformed configurations
    xyRef = [];       xyDef = [];  
    s = linspace(0, 1, 100);
    for i = 1:1:100
        xyRef = cat(1, xyRef, nrbeval(defAxisRef, s(i))');
        xyDef = cat(1, xyDef, nrbeval(defAxis, s(i))');
    end 
    fig4 = figure;
    figure(fig4);
    hold on
        plot(xyRef(:, 1), xyRef(:, 2));
        plot(xyDef(:, 1), xyDef(:, 2));
    hold off
    
    %% Unify Load-Displacement solutions
    NormLoadDisp = [uXNorm, ForceNorm, uYNorm, ForceNorm];
end
save('SquareFrameCompressed2ELem', 'L', 'b', 'h', 'E', 'numElemVector', 'freeDOFVector', 'relativeError', 'NormLoadDisp', 'xyDef', 'xyRef');
