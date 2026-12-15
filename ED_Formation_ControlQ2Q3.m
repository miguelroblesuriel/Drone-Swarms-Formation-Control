K = 50000;
mobile = [0,0,0,1,1,1,1];
T_values = [1,5,10,20,50];
T_plot = 5;
nTrials = 20;
methods = {'MLE','Kalman','Joint Kalman'};
rng(2026);

blue = [0.00 0.45 0.74];
orange = [0.90 0.60 0.00];
purple = [0.65 0.30 0.65];
gray = [0.50 0.50 0.50];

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
late = floor(0.8*K)+1:K+1;

MSE = zeros(nT,nM);
lateError = zeros(nT,nM);
MSE_noisy = 0;
lateError_noisy = 0;
delta_avg = zeros(K+1,nM+1);
trajectories = cell(1,nM+1);

delta_ideal = runControl(z,z_star,B,w,mobile,dt,K,'Noiseless',[],Pi);

for trial = 1:nTrials
    fprintf('Monte Carlo trial %d/%d\n', trial, nTrials);

    noise = zeros(M,2,K,nT);
    for k = 1:K
        v = reshape(randn(M*max(T_values),2)*C', M, max(T_values), 2);
        v_sum = cumsum(v,2);
        for r = 1:nT
            noise(:,:,k,r) = reshape(v_sum(:,T_values(r),:), M, 2)/T_values(r);
        end
    end

    [delta,z_history,mse] = runControl(z,z_star,B,w,mobile,dt,K,'Noisy',noise(:,:,:,1),Pi);
    MSE_noisy = MSE_noisy + mse/nTrials;
    lateError_noisy = lateError_noisy + mean(delta(late))/nTrials;
    delta_avg(:,1) = delta_avg(:,1) + delta/nTrials;
    if trial==1
        trajectories{1} = z_history;
    end

    for r = 1:nT
        for i = 1:nM
            [delta,z_history,mse] = runControl(z,z_star,B,w,mobile,dt,K,methods{i},noise(:,:,:,r),Pi);
            MSE(r,i) = MSE(r,i) + mse/nTrials;
            lateError(r,i) = lateError(r,i) + mean(delta(late))/nTrials;
            if T_values(r)==T_plot
                delta_avg(:,i+1) = delta_avg(:,i+1) + delta/nTrials;
                if trial==1
                    trajectories{i+1} = z_history;
                end
            end
        end
    end
end

RMSE = sqrt(MSE);
RMSE_noisy = sqrt(MSE_noisy);
t = (0:K)*dt;
names = {'Noisy','MLE','Kalman','Joint Kalman'};

figure
semilogy(t, delta_ideal, 'Color','k', 'LineWidth',1.8)
hold on
semilogy(t, delta_avg(:,1), '--', 'Color',gray, 'LineWidth',1.5)
semilogy(t, delta_avg(:,2), 'Color',orange, 'LineWidth',1.8)
semilogy(t, delta_avg(:,3), 'Color',blue, 'LineWidth',1.8)
semilogy(t, delta_avg(:,4), 'Color',purple, 'LineWidth',1.8)
grid on
xlabel('Time [s]')
ylabel('\delta(k) [m]')
title(sprintf('Formation convergence - T = %d, %d trials', T_plot, nTrials))
legend([{'Noiseless'},names], 'Location','best')
set(gca,'FontSize',11)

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
    h_traj = plot(squeeze(z_history(m,1,:))', squeeze(z_history(m,2,:))', '--', 'Color',blue, 'LineWidth',1.5);
    h_fixed = plot(z_star(f,1), z_star(f,2), 'o', 'MarkerSize',8, 'MarkerFaceColor',orange, 'MarkerEdgeColor',orange);
    h_initial = plot(z(m,1), z(m,2), 'o', 'MarkerSize',8, 'MarkerFaceColor','none', 'MarkerEdgeColor',blue, 'LineWidth',1.5);
    h_final = plot(z_history(m,1,end), z_history(m,2,end), 'o', 'MarkerSize',6, 'MarkerFaceColor',blue, 'MarkerEdgeColor',blue);
    h_target = plot(z_star(m,1), z_star(m,2), 'kx', 'MarkerSize',11, 'LineWidth',1.5);
    axis equal
    xlim([min(all_z(:,1))-0.25, max(all_z(:,1))+0.25])
    ylim([min(all_z(:,2))-0.25, max(all_z(:,2))+0.25])
    set(gca,'FontSize',11)
    grid on
    box on
    xlabel('x [m]')
    ylabel('y [m]')
    title(names{i})
end
lgd = legend([h_fixed,h_initial,h_target,h_final,h_traj(1)], ...
    {'Fixed agents','Initial positions','Target positions','Final positions','Trajectories'}, ...
    'Orientation','horizontal');
lgd.Layout.Tile = 'south';

fprintf('\n===== %d MONTE CARLO TRIALS =====\n', nTrials);
fprintf('\nRELATIVE STATE ESTIMATION RMSE [m]\n');
disp(array2table([T_values(:),RMSE], 'VariableNames',{'T','MLE','Kalman','Joint_Kalman'}));
fprintf('LATE-TIME FORMATION ERROR [m]\n');
disp(array2table([T_values(:),lateError], 'VariableNames',{'T','MLE','Kalman','Joint_Kalman'}));
fprintf('Noisy estimation RMSE: %.6f m\n', RMSE_noisy);
fprintf('Noisy late-time error: %.6f m\n', lateError_noisy);
fprintf('Noiseless late-time error: %.6f m\n', mean(delta_ideal(late)));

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