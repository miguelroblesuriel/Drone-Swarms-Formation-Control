load('data.mat');
K = 50000;
mobile = [0,0,0,1,1,1,1];
T_values = [1,5,10,20,50];
T_plot = 5;
nTrials = [1,5,10,15,20];
methods = {'MLE','Kalman','Joint Kalman'};
rng(2026);

z = double(z);
z_star = double(z_star);

[i_edge,j_edge] = find(triu(L~=0,1));
B = zeros(M,N);
for e = 1:M
    B(e,i_edge(e)) = -1;
    B(e,j_edge(e)) = 1;
end
w = L(sub2ind([N,N],i_edge,j_edge));
Pi = B*pinv(B);
C = chol(R,'lower');

nT = length(T_values);
nM = length(methods);
nN = length(nTrials);
late = floor(0.8*K)+1:K+1;

MSE = zeros(nT,nM,nN);
lateError = zeros(nT,nM,nN);
MSE_noisy = zeros(nN,1);
lateError_noisy = zeros(nN,1);
delta_avg = zeros(K+1,nM+1,nN);
sum_MSE = zeros(nT,nM);
sum_late = zeros(nT,nM);
sum_MSE_noisy = 0;
sum_late_noisy = 0;
sum_delta = zeros(K+1,nM+1);
trajectories = cell(1,nM+1);

delta_ideal = runControl(z,z_star,B,w,mobile,dt,K,'Noiseless',[],Pi);

for trial = 1:max(nTrials)
    fprintf('Monte Carlo trial %d/%d\n', trial, max(nTrials));

    noise = zeros(M,2,K,nT);
    for k = 1:K
        v = reshape(randn(M*max(T_values),2)*C', M, max(T_values), 2);
        v_sum = cumsum(v,2);
        for r = 1:nT
            noise(:,:,k,r) = reshape(v_sum(:,T_values(r),:), M, 2)/T_values(r);
        end
    end

    [delta,z_history,mse] = runControl(z,z_star,B,w,mobile,dt,K,'Noisy',noise(:,:,:,1),Pi);
    sum_MSE_noisy = sum_MSE_noisy + mse;
    sum_late_noisy = sum_late_noisy + mean(delta(late));
    sum_delta(:,1) = sum_delta(:,1) + delta;
    if trial==1
        trajectories{1} = z_history;
    end

    for r = 1:nT
        for i = 1:nM
            [delta,z_history,mse] = runControl(z,z_star,B,w,mobile,dt,K,methods{i},noise(:,:,:,r),Pi);
            sum_MSE(r,i) = sum_MSE(r,i) + mse;
            sum_late(r,i) = sum_late(r,i) + mean(delta(late));
            if T_values(r)==T_plot
                sum_delta(:,i+1) = sum_delta(:,i+1) + delta;
                if trial==1
                    trajectories{i+1} = z_history;
                end
            end
        end
    end

    for n = find(nTrials==trial)
        MSE(:,:,n) = sum_MSE/trial;
        lateError(:,:,n) = sum_late/trial;
        MSE_noisy(n) = sum_MSE_noisy/trial;
        lateError_noisy(n) = sum_late_noisy/trial;
        delta_avg(:,:,n) = sum_delta/trial;
    end
end

RMSE = sqrt(MSE);
RMSE_noisy = sqrt(MSE_noisy);
t = (0:K)*dt;
names = {'Noisy','MLE','Kalman','Joint Kalman'};

for n = 1:nN
    figure
    semilogy(t, delta_ideal, 'k', t, delta_avg(:,:,n))
    grid on
    xlabel('Time [s]')
    ylabel('\delta(k) [m]')
    title(sprintf('Formation convergence - T = %d, %d trials', T_plot, nTrials(n)))
    legend([{'Noiseless'},names])
end

f = find(~mobile);
m = find(mobile);
all_z = z_star;
for i = 1:nM+1
    all_z = [all_z; reshape(permute(trajectories{i},[1,3,2]),[],2)];
end

figure
tiledlayout(2,2)
for i = 1:nM+1
    nexttile
    hold on
    z_history = trajectories{i};
    h_traj = plot(squeeze(z_history(m,1,:))', squeeze(z_history(m,2,:))', 'b--');
    h_fixed = plot(z_star(f,1), z_star(f,2), 'ro', 'MarkerFaceColor','r');
    h_initial = plot(z(m,1), z(m,2), 'bo');
    h_final = plot(z_history(m,1,end), z_history(m,2,end), 'bo', 'MarkerFaceColor','b');
    h_target = plot(z_star(m,1), z_star(m,2), 'kx', 'MarkerSize',10);
    axis equal
    xlim([min(all_z(:,1))-0.25, max(all_z(:,1))+0.25])
    ylim([min(all_z(:,2))-0.25, max(all_z(:,2))+0.25])
    grid on
    xlabel('x [m]')
    ylabel('y [m]')
    title(names{i})
end
lgd = legend([h_fixed,h_initial,h_target,h_final,h_traj(1)], ...
    {'Fixed agents','Initial positions','Target positions','Final positions','Trajectories'}, ...
    'Orientation','horizontal');
lgd.Layout.Tile = 'south';

r = find(T_values==T_plot);
figure
subplot(2,1,1)
plot(nTrials, reshape(RMSE(r,:,:),nM,nN)', '-o')
grid on
xlabel('Monte Carlo trials')
ylabel('RMSE [m]')
title(sprintf('Estimation RMSE - T = %d', T_plot))
legend(methods)
subplot(2,1,2)
plot(nTrials, reshape(lateError(r,:,:),nM,nN)', '-o')
grid on
xlabel('Monte Carlo trials')
ylabel('Error [m]')
title(sprintf('Late-time formation error - T = %d', T_plot))
legend(methods)

for n = 1:nN
    fprintf('\n===== %d MONTE CARLO TRIALS =====\n', nTrials(n));
    fprintf('\nRELATIVE STATE ESTIMATION RMSE [m]\n');
    disp(array2table([T_values(:),RMSE(:,:,n)], 'VariableNames',{'T','MLE','Kalman','Joint_Kalman'}));
    fprintf('LATE-TIME FORMATION ERROR [m]\n');
    disp(array2table([T_values(:),lateError(:,:,n)], 'VariableNames',{'T','MLE','Kalman','Joint_Kalman'}));
    fprintf('Noisy estimation RMSE: %.6f m\n', RMSE_noisy(n));
    fprintf('Noisy late-time error: %.6f m\n', lateError_noisy(n));
end
fprintf('\nNoiseless late-time error: %.6f m\n', mean(delta_ideal(late)));

function [delta,z_history,mse] = runControl(z,z_star,B,w,mobile,dt,K,method,noise,Pi)
    u = zeros(size(z));
    z_history = zeros(size(z,1),2,K+1);
    delta = zeros(K+1,1);
    z_history(:,:,1) = z;
    delta(1) = sum(vecnorm(z-z_star,2,2));
    squaredError = 0;
    k = 1;
    while k<=K
        s = B*z;
        if strcmp(method,'Noiseless')
            s_hat = s;
        else
            x = s + noise(:,:,k);
            if strcmp(method,'Noisy') || strcmp(method,'MLE') || k==1
                s_hat = x;
            else
                s_pred = s_hat + dt*B*u;
                s_hat = s_pred + (x-s_pred)/k;
            end
            if strcmp(method,'Joint Kalman')
                s_hat = Pi*s_hat;
            end
        end
        u = mobile(:).*(B'*(w.*s_hat));
        z = z+dt*u;
        z_history(:,:,k+1) = z;
        delta(k+1) = sum(vecnorm(z-z_star,2,2));
        squaredError = squaredError + norm(s_hat-s,'fro')^2;
        k = k+1;
    end
    mse = squaredError/(size(B,1)*K);
end