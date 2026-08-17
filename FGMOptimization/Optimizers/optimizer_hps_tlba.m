function [finalLocation, finalFitness] = optimizer_hps_tlba(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound)
%   This function determines the minimum of a given objective function using A Hybrid Particle-Swarm-Teaching-Learning-Based Algorithm (HPS-TLBA)

%   determine the inertia weight
w = para(1);

%   determine the acceleration constants
c1 = para(2);

c2 = para(3);

%   initiate the results
finalLocation = zeros(numVar, numRun);

finalFitness = zeros(1, numRun);

%   determine the maximum velocity
velocityMax = 0.5*(upperBound - lowerBound);

for run = 1:1:numRun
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
    
    %   get initial particle best location
    particleBestLocation = location;

    %   get initial table of particle best fitness
    particleBestFitness = zeros(1, numParticle);

    for particle = 1:1:numParticle
        particleBestFitness(particle) = fitnessFunc(particleBestLocation(:, particle));
    end

    %   determine the global best
    [~, order] = sort(particleBestFitness);
    
    globalBestFitness = particleBestFitness(order(1));

    %   determine the location of the global best
    globalBestLocation = particleBestLocation(:, order(1));

    %%   main loop of the Hybrid Particle-Swarm-Teaching-Learning-Based Algorithm for each run
    for iter = 1:1:numIter
        for particle = 1:1:numParticle
            %   update the velocity
            for var = 1:1:numVar
                velocity(var, particle) = w*(0.978^(iter - 1))*velocity(var, particle) + rand*c1*(particleBestLocation(var, particle) - location(var, particle)) + rand*c2*(globalBestLocation(var) - location(var, particle));
            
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
            fitness = fitnessFunc(location(:, particle));

            %   update the particle best fitness and location
            if fitness < particleBestFitness(particle)
                particleBestFitness(particle) = fitness;

                particleBestLocation(:, particle) = location(:, particle);
            end
        end
        %% learner phase
        for particle_i = 1:1:numParticle
            particle_j = randi([1 numParticle],1);
            %   determine the location of particle i
        if  particleBestFitness(particle_i) < particleBestFitness(particle_j)
            for var = 1:1:numVar
                location(var, particle_i) = location(var, particle_i) + rand*(location(var, particle_i) - particleBestLocation(var,particle_j));

                if location(var, particle_i) > upperBound(var)
                   location(var, particle_i) = upperBound(var);

                elseif location(var, particle_i) < lowerBound(var)
                       location(var, particle_i) = lowerBound(var);            
                end
            end 
        elseif particleBestFitness(particle_i) > particleBestFitness(particle_j)
            for var = 1:1:numVar
                location(var, particle_i) = location(var, particle_i) + rand*(particleBestLocation(var,particle_j) - location(var, particle_i));

                if location(var, particle_i) > upperBound(var)
                   location(var, particle_i) = upperBound(var);

                elseif location(var, particle_i) < lowerBound(var)
                       location(var, particle_i) = lowerBound(var);            
                end
            end             
        end
      
            %   determine the fitness value
            fitness = fitnessFunc(location(:, particle_i));

            %   update the particle best fitness and location
            if fitness < particleBestFitness(particle_i)
                particleBestFitness(particle_i) = fitness;

                particleBestLocation(:, particle_i) = location(:, particle_i);
            end
        end
    %   determine the global best
    [~, order] = sort(particleBestFitness);
    
    globalBestFitness = particleBestFitness(order(1));

    globalBestLocation = particleBestLocation(:, order(1));
    end
    
    %   save the results
    finalFitness(run) = globalBestFitness;
    
    finalLocation(:, run) = globalBestLocation;
end
end