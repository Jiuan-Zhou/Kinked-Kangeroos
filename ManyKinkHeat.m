% Kink Dynamics 

%phi^4 kink.

%Define the domain length and points in the lattice for x and t

L = 25;

% Total number of grid points, including both boundaries
N = 1001;

x = linspace(-L,L,N)';
dx = x(2)-x(1);

dt = 0.02;
T = 120;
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

t_collide = 75;
positions = [-20,-15,-10,-5,5,10,15,20];
velocities = -positions / t_collide;

phi0 = -ones(N,1);
v0 = zeros(N,1);

for i= 1:length(positions) 

    gamma = 1/sqrt(1-velocities(i).^2);

    profile = tanh(gamma*(x-positions(i)));

    sign = (-1)^(i+1);

    phi0 = phi0 + sign*profile;

    v0 = v0 -sign*velocities(i)*lapx*profile;


end



%Set the intial second time derivitive (Only in the interior so I can create absorbing BCs on the boundary to allow for energy escape from the field in its finite size representation).

phi0xx = lapxx*phi0;

acc0 = zeros(N,1);

acc0(2:N-1) = phi0xx(2:N-1) + 2*phi0(2:N-1) - 2*phi0(2:N-1).^3;

%First time step

phi_old = phi0;

phi = phi0 + dt*v0 + 0.5*dt^2*acc0;

%Find the initial energy density

%epsilon = 0.5*v0.^2 + 0.5*(lapx*phi0).^2 + 0.5*(1-phi0.^2).^2;

%Evolve the kink displacement through time.
PhiAll = zeros(N,Nt+1);
PhiAll(:,1) = phi0;

for n = 1:Nt-1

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
    
    % ENERGY DENSITY
    phit = (phi_new-phi_old)/(2*dt);

    epsilon = 0.5*phit.^2 + 0.5*(lapx*phi).^2 + 0.5*(1-phi.^2).^2;
    PhiAll(:,n+1) = phi;

    

    %iterate forward one time level
    phi_old = phi;
    phi = phi_new;

end

figure;
allt = 0:dt:T;
surf(allt,x,PhiAll)
shading interp
colorbar('northoutside','FontSize',30);
ylim([-20,20])
xlabel("t","FontSize",30)
ylabel("x","FontSize",30)
zlabel("$\phi(x,t)$","FontSize",30,"Interpreter","latex")
view(2)