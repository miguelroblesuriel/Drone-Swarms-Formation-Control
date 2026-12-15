load('data.mat');
K = 30000;
mobile = [0,0,0,1,1,1,1];
m = find(mobile);
f = find(~mobile);
u = zeros(N,2);
z_history = zeros(N,2,K+1);
delta = zeros(K+1,1);
z_history(:,:,1) = z;
delta(1) = sum(vecnorm(z-z_star,2,2));
k = 1;
while k<=K
    for i = 1:N
        u(i,:) = -mobile(i)*L(i,:)*(z-z(i,:));
    end
    z = z+dt*u;
    z_history(:,:,k+1) = z;
    delta(k+1) = sum(vecnorm(z-z_star,2,2));
    k = k+1;
end

fprintf('Simulation duration:     %.1f s\n', K*dt);
fprintf('Initial formation error: %.4f m\n', delta(1));
fprintf('Final formation error:   %.4f m\n', delta(end));

figure
hold on
h_traj = plot(squeeze(z_history(m,1,:))', squeeze(z_history(m,2,:))', 'b--');
h_fixed = plot(z_star(f,1), z_star(f,2), 'ro', 'MarkerFaceColor','r');
h_initial = plot(z_history(m,1,1), z_history(m,2,1), 'bo');
h_final = plot(z(m,1), z(m,2), 'bo', 'MarkerFaceColor','b');
h_target = plot(z_star(m,1), z_star(m,2), 'kx', 'MarkerSize',10);
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
title('Noiseless formation control')
legend([h_fixed,h_initial,h_target,h_final,h_traj(1)], ...
    {'Fixed agents','Initial positions','Target positions','Final positions','Trajectories'}, ...
    'Location','southoutside')

figure
plot((0:K)*dt, delta)
grid on
xlabel('Time [s]')
ylabel('\delta(k) [m]')
title('Formation convergence error')