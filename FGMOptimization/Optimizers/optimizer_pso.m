function [finalLocation, finalFitness, finalConvergence] = optimizer_pso(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound, patchObject)
%   This function determines the minimum of a given objective function using Particle Swarm Optimization (PSO)

%   determine the inertia weight
w = para(1);

%   determine the acceleration constants
c1 = para(2);

c2 = para(3);

%   initiate the results
finalLocation = zeros(numVar, numRun);

finalFitness = zeros(1, numRun);

finalConvergence = zeros(3, numIter, numRun);

%   determine the maximum velocity
velocityMax = 0.5*(upperBound - lowerBound);

for run = 1:1:numRun
    fprintf('Processing run %d\n', run);
    
% INITIALIZATION
inparticle=0;

while (inparticle==0)
    %   initiate the location
    location = zeros(numVar, numParticle);
    
    for particle = 1:1:numParticle
        for var = 1:1:numVar
            location(var, particle) = lowerBound(var) + rand*(upperBound(var) - lowerBound(var));
        end
    end

    %   initiate the velocity
    velocity = zeros(numVar, numParticle);

    for particle = 1:1:numParticle
        for var = 1:1:numVar
            velocity(var, particle) = lowerBound(var) + rand*(upperBound(var) - lowerBound(var));
            
            if abs(velocity(var, particle)) > velocityMax(var)
                velocity(var, particle) = sign(velocity(var, particle))*velocityMax(var);
            end
        end
    end
    
    %   initiate the location for partilce best
    localBestLocation = location;

    %   initiate the table for particle best
    localBestFitness = zeros(1, numParticle);

    for particle = 1:1:numParticle
        localBestFitness(particle) = fitnessFunc(localBestLocation(:, particle), patchObject);
        
        % count the number of intiail feasible particles
        if localBestFitness(particle) < 10^50
            inparticle = inparticle + 1;
        end
    end 
end

    %   determine the global best
    [~, order] = sort(localBestFitness);
    
    globalBestFitness = localBestFitness(order(1));

    globalBestLocation = localBestLocation(:, order(1));  
    
%   MAIN LOOP OF THE PARTICLE SWARM OPTIMIZATION FOR EACH RUN
    for iter = 1:1:numIter
        fprintf('Processing run %d, iteration %d\n', run, iter);
        
        finalConvergence(2, iter, run)= 10^6;
        
        for particle = 1:1:numParticle
            %   update the velocity
            for var = 1:1:numVar
                velocity(var, particle) = w*(0.975^(iter - 1))*velocity(var, particle) + rand*c1*(localBestLocation(var, particle) - location(var, particle)) + rand*c2*(globalBestLocation(var) - location(var, particle));
            
                if abs(velocity(var, particle)) > velocityMax(var)
                    velocity(var, particle) = sign(velocity(var, particle))*velocityMax(var);
                end
            end

            %   update the location
            location(:, particle) = location(:, particle) + velocity(:, particle);

            for var = 1:1:numVar
                if location(var, particle) > upperBound(var)
                    location(var, particle) = upperBound(var);
                    
                    velocity(var, particle) = -velocity(var, particle);
                elseif location(var, particle) < lowerBound(var)
                    location(var, particle) = lowerBound(var);
                    
                    velocity(var, particle) = -velocity(var, particle);
                end
            end

            %   determine the fitness value
            [fitness, compliance] = fitnessFunc(location(:, particle), patchObject);

            %   update the local best fitness and location
            if fitness < localBestFitness(particle)
                localBestFitness(particle) = fitness;

                localBestLocation(:, particle) = location(:, particle);
            end

            %   update the global best fitness and location
            if fitness < globalBestFitness
                globalBestFitness = fitness;

                globalBestLocation = location(:, particle);
            end
            
%            if compliance < finalConvergence(2, iter, run)
%             finalConvergence(2, iter, run) = compliance;
%            end
           finalConvergence(3, iter, run) = finalConvergence(3, iter, run)+ compliance/numParticle;
        end
        
        finalConvergence(1, iter, run) = iter;
        
        finalConvergence(2, iter, run) = globalBestFitness;
    end
    
    fprintf('=============================================================\n');
    
    %   save the results
    finalFitness(run) = globalBestFitness;
    
    finalLocation(:, run) = globalBestLocation;
    
end
end