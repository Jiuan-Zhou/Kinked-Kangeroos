L = 20;
dx = 0.05;
dt = 0.025;
T = 10;

x = -L:dx:L;
t = 0:dt:T;
num_xpts = length(x);
num_tpts = length(t);

phi = zeros(num_xpts, num_tpts);
phi(:,1) = tanh(x'); % initial condition

% first time step
for k = 2:(num_xpts-1)
    phi(k,2) = phi(k,1) + (dt)^2/2*((phi(k-1,1) - 2*phi(k,1) + phi(k+1,1)) ...
        /(dx)^2 + 2*phi(k,1)*(1-(phi(k,1))^2));
end

% set the boundary values for the first time step
phi(1,2) = -1;
phi(end,2) = 1;


% main time steps
for n = 3:num_tpts
    for k = 2:(num_xpts-1)
        phi(k,n) = (dt/dx)^2*(phi(k-1,n-1) - 2*phi(k,n-1) + phi(k+1, n-1))...
            + (dt)^2*2*phi(k,n-1)*(1-(phi(k,n-1)^2)) + ...
            2*phi(k,n-1) - phi(k,n-2);
    end
    phi(1,n) = -1;  %boundary values for every time step
    phi(end,n) = 1;
end

plot(x,phi(:,1), "r.-","LineWidth",1.2);
hold on;
plot(x,phi(:,101), "g-","LineWidth",1.2);
plot(x,phi(:,end), "b","LineWidth",1.2);
hold off;
xlabel("x");
ylabel("\phi(x,t)");
legend("t = 0","t = 5","t = 10");

max_error = max(abs(phi(:,end) - phi(:,1)))

