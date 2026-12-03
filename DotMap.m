%Define the domain length and points in the lattice for x and t
L = 15;
% Total number of grid points, including both boundaries
N = 501;
%total number
dt = 0.01;
T = 100;


allt = 0:dt:T;
x = linspace(-L,L,N);
velocities = 0.18:0.0001:0.3;

bounces = zeros(size(velocities));

for k = 1:length(velocities)
    bounces(k) = counting(velocities(k),L,N,dt,T);
end
scatter(velocities, bounces, 'k', 'filled')

xlabel('$v$','FontSize',30,'Interpreter','latex')
ylabel('Number of threshold events','FontSize',30,'Interpreter','latex')

xlim([0.18 0.30])

xticks(0.18:0.02:0.30)
yticks(0:max(bounces))

set(gca,'FontSize',18)

grid on
box on

function numbounces = counting(velocity,L,N,dt,T)    

% Kink Dynamics 
    
    numbounces = 0;
    
    x = linspace(-L,L,N)';
    dx = x(2)-x(1);
    

    Nt = round(T/dt);
    
    r = dt/dx;
    
    if r > 1
        error('CFL condition violated: dt/dx must be no larger than 1.');
    end
    
    %Construct the Laplacian matrices using finite difference method
    
    one_vec = ones(N,1);
    lapxx = spdiags([one_vec, -2*one_vec, one_vec],[1,0,-1],N,N);
    lapxx = (1/dx.^2)*lapxx;
    
    %Construct the first derivitive laplacian for the velocity.
    
    lapx = spdiags([-one_vec, one_vec],[-1,1],N,N)/(2*dx);
    
    lapx(1,:) = 0;
    lapx(1,1:3) = [-3 4 -1]/(2*dx);
    
    lapx(end,:) = 0;
    lapx(end,end-2:end) = [1 -4 3]/(2*dx);
    
    % Set the boundary conditions
    
    
    %%DIRICHLET
    %bound = zeros(N,1);
    %bound(1) = -1/(dx).^2;
    %bound(end) = -1/(dx).^2;
    
    %%ABSORBING
    
    R = (r-1)/(r+1);
    
    %Create the Lorentz boost to move the kink and anti kink in space
    
    vK = velocity; %In units of speed of light
    vAK = -vK;
    
    gammaK = 1/sqrt(1-vK.^2);
    gammaAK = 1/sqrt(1-vAK.^2); 
    
    %Initiate a starting point for the kink and anti kink
    
    x0 = -5;
    
    xanti0 = 5;
    
    %Give an initial kink and antikink
    
    kink = tanh(gammaK*(x-x0));
    antikink = tanh(gammaAK*(x-xanti0));
    
    
    %Define the field
    
    phi0 = kink - antikink - 1;
    
    %Set the initial velocity of the field.
    
    vkink = vK;
    vantikink = vAK;
    
    
    v0 = - vkink*lapx*kink + vantikink*lapx*antikink;
    
    %Set the intial second time derivitive (Only in the interior so I can create absorbing BCs on the boundary to allow for energy escape from the field in its finite size representation).
    
    phi0xx = lapxx*phi0;
    
    acc0 = zeros(N,1);
    
    acc0(2:N-1) = phi0xx(2:N-1) + 2*phi0(2:N-1) - 2*phi0(2:N-1).^3;
    
    %First time step
    
    phi_old = phi0;
    
    phi = phi0 + dt*v0 + 0.5*dt^2*acc0;
    
   %Prerequisite for the threshold
    notpassed = true;
    lowthreshold = -1.5;
    reset = -1.2;
    centre = round((N+1)/2);


    %Evolve the kink displacement through time.
    
    for n = 1:Nt
    
        %Define the spacial derivative
        phixx = lapxx*phi;
    
        %new d2phi/dt2
        acc = zeros(N,1);
        acc(2:N-1) = phixx(2:N-1) + 2*phi(2:N-1) - 2*phi(2:N-1).^3;
    
        %initialise the new phi, with endpoints
        phi_new = zeros(N,1);
    
        %perform central difference in time (ONLY on interior)
        phi_new(2:N-1) = 2*phi(2:N-1) - phi_old(2:N-1) + dt^2*acc(2:N-1);
    
        % ABSORBANT BOUNDARIES
    
        % Left boundary
        phi_new(1) = phi(2) + R*(phi_new(2)-phi(1));
    
        % Right boundary
        phi_new(end) = phi(end-1) + R*(phi_new(end-1)-phi(end));
        
        %find if the field goes below the threshold


        if phi(centre) <= lowthreshold && notpassed 
            numbounces = numbounces + 1;
            notpassed = false;
        end
        if phi(centre) >= reset && ~notpassed
            notpassed = true;
        end
        %iterate forward one time level
        phi_old = phi;
        phi = phi_new;
    
    end
end