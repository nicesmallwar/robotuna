%[text] # Plot the LAEBT simulation results
%[text] The figures use the same notation as the lecture. Each block below corresponds to one diagnostic figure so that students can easily identify which quantities are being plotted.
function laebtPlotSimulationResults(sim,Pow,W,P)
t = sim.t;
X = sim.X;
F_LAEBT = sim.F_LAEBT;
Fres = sim.F_resistive;
M_LAEBT_head = sim.M_LAEBT_head;
thetaRel = sim.thetaRel;
thetaRef = sim.thetaRef; %#ok<NASGU>
tauActive = sim.tauActive;
    nq = P.n_link+2;
    nJ = P.n_link-1;
    speed = sqrt(sum(X(nq+1:nq+2,:).^2,1));
    uBody = zeros(size(t));
    for k = 1:numel(t)
        uBody(k) = bodyAxialVelocity(X(:,k),P);
    end

    thetaHead = X(3,:);
    omegaHead = X(nq+3,:);

    activeMask = logical(P.joint.prescribed(:));

%%
%[text] ## Figure 1 -- Linear kinematics
%[text] Head displacement is shown together with the translational speed. The head-first axial velocity is reported separately because lateral motion makes it different from the magnitude of the head velocity.
    % ---- Figure 1: linear kinematics ----
    figure('Name','Linear kinematics');
    subplot(2,1,1);
    plot(t,X(1,:),t,X(2,:));
    ylabel('Position [m]');
    legend('$x_{head}$','$z_{head}$','Location','best');
    title('Head position');

    subplot(2,1,2);
    plot(t,speed,t,-uBody);
    xlabel('Time [s]');
    ylabel('Speed [m/s]');
    legend('$\|v_{head}\|$','head-first axial speed','Location','best');
    title('Linear velocity');

%%
%[text] ## Figure 2 -- Angular kinematics
%[text] Relative joint rotations are the quantities prescribed or left passive. Head angle and angular velocity show the global recoil of the free swimmer.
    % ---- Figure 2: angular kinematics ----
    figure('Name','Angular kinematics');
    subplot(3,1,1);
    hold on;
    for j = 1:nJ
        plot(t,thetaRel(j,:)*180/pi,'DisplayName',jointLabel(j,P));
    end
    ylabel('Relative angle [deg]');
    legend('Location','best');
    title('Relative joint angles: prescribed constraints and passive response');

    subplot(3,1,2);
    plot(t,thetaHead*180/pi);
    ylabel('$\theta_{head}$ [deg]');
    title('Absolute head angle');

    subplot(3,1,3);
    plot(t,omegaHead*180/pi);
    xlabel('Time [s]');
    ylabel('$\dot{\theta}_{head}$ [deg/s]');
    title('Head angular velocity');

%%
%[text] ## Figure 3 -- Global hydrodynamic loads
%[text] The LAEBT resultant is the force of the fluid on the fish. The empirical resistive contribution is plotted separately so that the reactive model remains identifiable.
    % ---- Figure 3: global hydrodynamic loads ----
    figure('Name','Global hydrodynamic loads');
    subplot(3,1,1);
    plot(t,F_LAEBT(1,:),t,F_LAEBT(2,:));
    ylabel('$F_{LAEBT}$ [N]');
    legend('$F_x$','$F_z$','Location','best');
    title('Reactive LAEBT resultant force on the fish');

    subplot(3,1,2);
    plot(t,Fres(1,:),t,Fres(2,:));
    ylabel('$F_{drag}$ [N]');
    legend('$F_x$','$F_z$','Location','best');
    if P.hydro.useResistiveForce
        title('Empirical resistive/drag resultant force');
    else
        title('Empirical resistive/drag force (disabled)');
    end

    subplot(3,1,3);
    plot(t,M_LAEBT_head);
    xlabel('Time [s]');
    ylabel('$M_{LAEBT,head}$ [N m]');
    title('Reactive hydrodynamic moment about the head');

%%
%[text] ## Figure 4 -- Required active torque
%[text] Only prescribed joints require an active constraint torque. Passive joints are omitted because $\tau_{mus}=0$ there by construction.
    % ---- Figure 4: active joint torque only ----
    figure('Name','Required active joint torque');
    hold on;
    activeIdx = find(activeMask);
    if isempty(activeIdx)
        axis off;
        text(0.5,0.5,'No active joints: all joints are passive', ...
            'HorizontalAlignment','center','Units','normalized');
    else
        for jj = 1:numel(activeIdx)
            j = activeIdx(jj);
            plot(t,tauActive(j,:),'DisplayName',sprintf('Joint %d (active)',j));
        end
        xlabel('Time [s]');
        ylabel('$\tau_{mus}$ [N m]');
        legend('Location','best');
        title('Muscular/actuator torque required at active joints');
    end

%%
%[text] ## Figure 5 -- Compact power decomposition
%[text] This figure keeps the four quantities used in the lecture: $P_{el}$, $P_k$, $P_w$ and $P_{mus}$.
    % ---- Figure 5: the four powers used in the lecture ----
    figure('Name','General power decomposition');
    subplot(2,1,1);
    plot(t,Pow.P_el,t,Pow.P_k,t,Pow.P_w,t,Pow.P_mus);
    ylabel('Power [W]');
    legend('$P_{el}$','$P_k$','$P_w$','$P_{mus}$','Location','best');
    title('Compact power view (detailed split in Fig. 6)');

    subplot(2,1,2);
    plot(t,Pow.W_el,t,Pow.W_k,t,Pow.W_w,t,Pow.W_mus);
    xlabel('Time [s]');
    ylabel('Work / energy [J]');
    legend('$\int P_{el}dt$','$\int P_kdt$', ...
           '$\int P_wdt$','$\int P_{mus}dt$','Location','best');
    title('Cumulative work associated with the four lecture powers');

%%
%[text] ## Figure 6 -- Detailed power and energy decomposition
%[text] Damping and empirical drag are displayed as positive losses. $P_{k,x}$ isolates longitudinal acceleration, while $P_{k,\perp}$ contains the remaining oscillatory/reactive kinetic storage.
    % ---- Figure 6: fully decomposed power and cumulative energy ----
    % Here damping and drag are plotted as POSITIVE losses. P_k,x retains the
    % inertial-load sign, so it is negative while longitudinal kinetic energy
    % is increasing. P_w is the LAEBT fluid power with empirical drag removed.
    figure('Name','Detailed power and energy decomposition');
    subplot(2,1,1);
    plot(t,Pow.P_el, ...
         t,Pow.P_damp_loss, ...
         t,Pow.P_drag, ...
         t,Pow.P_k_vertical, ...
         t,Pow.P_k_horizontal, ...
         t,Pow.P_w, ...
         t,Pow.P_mus);
    hold on;
    yline(0,'k:');
    ylabel('Power [W]');
    legend('$P_{el}$', ...
           '$P_{damp}$ (loss)', ...
           '$P_{drag}$', ...
           '$P_{k,\perp}$ (vertical/oscillatory)', ...
           '$P_{k,x}$', ...
           '$P_w$ (LAEBT, no drag)', ...
           '$P_{mus}$', ...
           'Location','best');
    title('Detailed instantaneous power decomposition');

    subplot(2,1,2);
    plot(t,Pow.W_el, ...
         t,Pow.W_damp_loss, ...
         t,Pow.W_drag, ...
         t,Pow.W_k_vertical, ...
         t,Pow.W_k_horizontal, ...
         t,Pow.W_w, ...
         t,Pow.W_mus);
    hold on;
    yline(0,'k:');
    xlabel('Time [s]');
    ylabel('Cumulative energy / work [J]');
    legend('$\int P_{el}dt$', ...
           '$\int P_{damp}dt$', ...
           '$\int P_{drag}dt$', ...
           '$\int P_{k,\perp}dt$', ...
           '$\int P_{k,x}dt$', ...
           '$\int P_wdt$', ...
           '$\int P_{mus}dt$', ...
           'Location','best');
    title('Cumulative contributions of the detailed power terms');

%%
%[text] ## Figure 7 -- Grouped energy budget
%[text] The grouped loss is
%[text]{"align":"center"} $\displaystyle P_{lost}=P_{drag}+P_{damp,loss}+P_w-TU,$
%[text] and the corresponding balance is
%[text]{"align":"center"} $\displaystyle P_{mus}+P_{el}+P_k-TU-P_{lost}=0.$
    % ---- Figure 7: grouped energetic interpretation ----
    % P_lost = P_drag + P_damp + (P_w - T*U).
    % The parenthesis is the wake-loss part of the LAEBT fluid power. T*U is
    % plotted separately because it is useful propulsive power, not a loss.
    % The grouped balance is
    %   P_mus + P_el + P_k,total - T*U - P_lost = 0.
    figure('Name','Grouped power and energy budget');
    subplot(2,1,1);
    plot(t,Pow.P_el, ...
         t,Pow.P_lost, ...
         t,Pow.P_k, ...
         t,Pow.P_TU, ...
         t,Pow.P_mus);
    hold on;
    yline(0,'k:');
    ylabel('Power [W]');
    legend('$P_{el}$', ...
           '$P_{lost}=P_{drag}+P_{damp}+P_w-TU$', ...
           '$P_{k,total}=P_{k,\perp}+P_{k,x}$', ...
           '$TU$ (useful)', ...
           '$P_{mus}$', ...
           'Location','best');
    title('Grouped instantaneous power budget');

    subplot(2,1,2);
    plot(t,Pow.W_el, ...
         t,Pow.W_lost, ...
         t,Pow.W_k, ...
         t,Pow.W_TU, ...
         t,Pow.W_mus);
    hold on;
    yline(0,'k:');
    xlabel('Time [s]');
    ylabel('Cumulative energy / work [J]');
    legend('$\int P_{el}dt$', ...
           '$E_{lost}$', ...
           '$\int P_{k,total}dt$', ...
           '$\int TU\,dt$', ...
           '$\int P_{mus}dt$', ...
           'Location','best');
    title('Grouped cumulative energy budget');

%%
%[text] ## Figure 8 -- Passive-stiffness optimization
%[text] The stiffness is effective when the elastic power compensates the reactive power, i.e. when $P_{el,j}+P_{k,j}$ is small while the required positive muscular work decreases.
    % ---- Figure 8: elastic/reactive powers to optimize, joint by joint ----
    figure('Name','Elastic-reactive joint optimization');
    for j = 1:nJ
        subplot(nJ,1,j);
        plot(t,Pow.P_el_byJoint(j,:), ...
             t,Pow.P_k_byJoint(j,:), ...
             t,Pow.P_el_byJoint(j,:)+Pow.P_k_byJoint(j,:),'k--');
        legend('$P_{el,j}$','$P_{k,j}$','$P_{el,j}+P_{k,j}$', ...
               'Location','best');
        ylabel('Power [W]');
        title(jointLabel(j,P));
        if j == nJ
            xlabel('Time [s]');
        end
    end

%%
%[text] ## Figure 9 -- Reactive kinetic-energy storage
%[text] This diagnostic makes the acceleration transient explicit. In periodic steady swimming, $P_k=-dT_k/dt$ must have zero cycle average; this is not required while the mean forward kinetic energy is still changing.
    % ---- Figure 9: energy-storage check ----
    figure('Name','Reactive kinetic-energy storage');
    subplot(2,1,1);
    plot(t,Pow.E_body,t,Pow.E_added,t,Pow.E_k,t,Pow.E_long);
    ylabel('Energy [J]');
    legend('$T_{body}$','$T_{added}$','$T_k$', ...
           '$T_{Gx}=\frac12 M V_{Gx}^2$','Location','best');
    title('Kinetic energy and longitudinal-acceleration diagnostic');

    subplot(2,1,2);
    plot(t,Pow.P_k,'LineWidth',1.0); hold on;
    yline(0,'k:');
    xlabel('Time [s]');
    ylabel('$P_k$ [W]');
    title('$P_k=-dT_k/dt$: zero mean over a periodic steady-state cycle');

    if ~isempty(W)
        %%
%[text] ## Figure 10 -- Wake diagnostics
%[text] These plots are produced only when the optional wake reconstruction has been requested.
        % ---- Figure 10: decoupled wake diagnostics ----
        figure('Name','Decoupled wake diagnostics');
        subplot(3,1,1);
        plot(W.t,W.GammaTailDipole);
        ylabel('$\mu_{TE}=C_\Gamma d_{TE}w_{TE}$ [m$^2$/s]');

        subplot(3,1,2);
        plot(W.t,W.GammaShed);
        ylabel('$\Gamma_{shed}$ [m$^2$/s]');

        subplot(3,1,3);
        plot(W.t,W.GammaWake,W.t,W.GammaTotal,'--');
        xlabel('Time [s]');
        ylabel('Circulation [m$^2$/s]');
        legend('$\sum\Gamma_{wake}$','$\mu_{TE}+\sum\Gamma_{wake}$', ...
            'Location','best');
    end

end

% IMPORTANT: animation block below copied verbatim from the tested v5_animcolor version.
% DO NOT MODIFY unless explicitly requested.


function label = jointLabel(j,P)
% Human-readable label used in joint legends and subplot titles.
    if P.joint.prescribed(j)
        label = sprintf('Joint %d (active/prescribed)',j);
    else
        label = sprintf('Joint %d (passive)',j);
    end
end

function u = bodyAxialVelocity(x,P)
% Axial velocity of the first-link COM; negative means head-first motion.
    nq = P.n_link+2;
    q = x(1:nq);
    dq = x(nq+1:end);
    theta = q(3:end);
    [tVec,nVec] = linkFrames(theta);
    J = pointJacobian(1,0.5*P.l_vec(1),nVec,P);
    u = tVec(1,:)*(J*dq);
end


function J = pointJacobian(i,xi,nVec,P)
% Translational Jacobian of a material point at coordinate xi on link i.
    n = P.n_link;
    J = zeros(2,n+2);
    J(:,1:2) = eye(2);
    for j = 1:i-1
        J(:,2+j) = P.l_vec(j)*nVec(j,:).';
    end
    J(:,2+i) = xi*nVec(i,:).';
end


function [tVec,nVec] = linkFrames(theta)
% Rows contain tangent and normal vectors of each link.
    tVec = [cos(theta),sin(theta)];
    nVec = [-sin(theta),cos(theta)];
end

