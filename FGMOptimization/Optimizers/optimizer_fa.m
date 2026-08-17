function [finalLocation, finalFitness] = optimizer_firefly(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound, patchObject)
%   This function determines the minimum of a given objective function using A Modified Firefly Algorithm (FA)

%   determine the attractiveness at r=0
beta0 = para(1);

%   determine the light absortion coefficient 
gamma = para(2);

%   determine the cooling factor
s = para(3);

%   initiate the results
finalLocation = zeros(numVar, numRun);

finalFitness = zeros(1, numRun);

%   determine the maximum possible distance
rmax = norm(upperBound - lowerBound);

for run = 1:1:numRun
    fprintf('Processing run %d\n', run);
    
    %   initiate the location
    location = zeros(numVar, numParticle);

    for particle = 1:1:numParticle
        for var = 1:1:numVar
            location(var, particle) = lowerBound(var) + rand*(upperBound(var) - lowerBound(var));
        end
    end
    
    %   get initial particle best location
    particleBestLocation = location;

    %   get initial table of particle best fitness
    particleBestFitness = zeros(1, numParticle);

    for particle = 1:1:numParticle
        particleBestFitness(particle) = fitnessFunc(particleBestLocation(:, particle), patchObject);
    end

    %   determine the global best
    [~, order] = sort(particleBestFitness);
    
    globalBestFitness = particleBestFitness(order(1));

    %   determine the location of the global best
    globalBestLocation = particleBestLocation(:, order(1));

    %%   main loop of the modified Firefly Algorithm for each run
    for iter = 1:1:numIter
        fprintf('Processing run %d, iteration %d\n', run, iter);
        
        for particle_i = 1:1:numParticle
            count = 0;
            
            for particle_j = 1:1:numParticle
                if particleBestFitness(particle_j) < particleBestFitness(particle_i)
                    count = count + 1;
                    
                    %   determine the normalized distance between i j
                    rij = norm(particleBestLocation(particle_j)-location(particle_i))/rmax;
                    
                    %   update the location
                    for var = 1:1:numVar
                        location(var, particle_i) = location(var, particle_i) + beta0*exp(-gamma*rij^2)*rand*(particleBestLocation(var,particle_j) - location(var, particle_i)) + s^(iter-1)*(rand-0.5)*rand*(upperBound(var)-lowerBound(var));

                        if location(var, particle_i) > upperBound(var)
                            location(var, particle_i) = upperBound(var);

                        elseif location(var, particle_i) < lowerBound(var)
                            location(var, particle_i) = lowerBound(var);            
                        end
                    end

                    %   determine the fitness value
                    fitness = fitnessFunc(location(:, particle_i), patchObject);

                    %   update the particle best fitness and location
                    if fitness < particleBestFitness(particle_i)
                        particleBestFitness(particle_i) = fitness;
                        
                        particleBestLocation(:, particle_i) = location(:, particle_i);
                    end
                end
            end
            %% Randomly move if particle_i is the brightest firefly
            if  count==0
                for var = 1:1:numVar
                    location(var, particle_i) = location(var, particle_i) + s^(iter-1)*(rand-0.5)*rand*(upperBound(var)-lowerBound(var));

                    if location(var, particle_i) > upperBound(var)
                       location(var, particle_i) = upperBound(var);

                    elseif location(var, particle_i) < lowerBound(var)
                       location(var, particle_i) = lowerBound(var);            
                    end
                 end

                 %   determine the fitness value
                 fitness = fitnessFunc(location(:, particle_i), patchObject);

                 %   update the particle best fitness and location
                 if fitness < particleBestFitness(particle_i)
                    particleBestFitness(particle_i) = fitness;
                    
                    particleBestLocation(:, particle_i) = location(:, particle_i);
                 end
            end
        end
        %   update the global best fitness and location
        [~, order] = sort(particleBestFitness);

        globalBestFitness = particleBestFitness(order(1));

        globalBestLocation = particleBestLocation(:, order(1));
    end
    
    fprintf('=============================================================\n');
    
    %   save the results
    finalFitness(run) = globalBestFitness;
    
    finalLocation(:, run) = globalBestLocation;
end

end