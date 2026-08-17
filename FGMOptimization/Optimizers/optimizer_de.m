function [finalLocation, finalFitness] = optimizer_de(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound)
%   This function determines the minimum of a given objective function using Differential Evolution (DE) algorithm

%   determin the scaling factor for mutation
F = para(1);

%   determine the constant crossover rate
Cr = para(2);

%   initiate the results
finalLocation = zeros(numVar, numRun);

finalFitness = zeros(1, numRun);

for run = 1:1:numRun
    %   initiate the population
    location = zeros(numVar, numParticle);
    
    for particle = 1:1:numParticle
        for var = 1:1:numVar
            location(var, particle) = lowerBound(var) + rand*(upperBound(var) - lowerBound(var));
        end
    end
    
    %   initiate the fitness
    localBestFitness = zeros(1, numParticle);
    
    for particle = 1:1:numParticle
        localBestFitness(particle) = fitnessFunc(location(:, particle));
    end
    
    for iter = 1:1:numIter
        %   mutation process
        mutation = zeros(numVar, numParticle);

        for particle = 1:1:numParticle
            for var = 1:1:numVar
                %   detemine the coefficient for mutation
                r1 = randi(numParticle);

                r2 = randi(numParticle);

                while (r2 == r1)
                    r2 = randi(numParticle);
                end

                r3 = randi(numParticle);

                while (r3 == r1) || (r3 == r2)
                    r3 = randi(numParticle);
                end
                
                %   mutation
                mutation(var, particle) = location(var, r1) + F*(location(var, r2) - location(var, r3));
                
                if mutation(var, particle) > upperBound(var)
                    mutation(var, particle) = upperBound(var);
                elseif mutation(var, particle) < lowerBound(var)
                    mutation(var, particle) = lowerBound(var);
                end
            end 
        end

        %   crossover process
        crossover = zeros(numVar, numParticle);

        for particle = 1:1:numParticle
            for var = 1:1:numVar
                a = rand;

                if a <= Cr
                    crossover(var, particle) = mutation(var, particle);
                else
                    crossover(var, particle) = location(var, particle);
                end
            end
        end

        %   selection process
        for particle = 1:1:numParticle
            %   determine the fitness value of the crossover candidate
            fitness = fitnessFunc(crossover(:, particle));

            if fitness < localBestFitness(particle)
                localBestFitness(particle) = fitness;

                location(:, particle) = crossover(:, particle);
            end
        end
    end
    
    %   determine the global best
    [~, order] = sort(localBestFitness);
    
    finalFitness(run) = localBestFitness(order(1));

    finalLocation(:, run) = location(:, order(1));
end

end

