clear;
close all;
clc;

%% Plot defaults
set(groot,'DefaultAxesFontSize',18);
set(groot,'DefaultTextFontSize',18);
set(groot,'DefaultLineLineWidth',2);
set(groot,'DefaultAxesXGrid','on');
set(groot,'DefaultAxesYGrid','on');
set(groot,'DefaultAxesGridLineStyle','--');
set(groot,'DefaultLineMarkerSize',8);
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
% Keep MATLAB dark theme, but use light figures
set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');
set(groot, 'defaultLegendColor', 'w');
set(groot, 'defaultAxesXColor', 'k');
set(groot, 'defaultAxesYColor', 'k');
set(groot, 'defaultAxesZColor', 'k');
set(groot, 'defaultTextColor', 'k');
set(groot, 'defaultLegendTextColor', 'k');

%% 1. Setup
% Mixed prescribed/passive relative joints. The fish is NOT
% fully prescribed: passive joints plus x_head, z_head and the rigid pitch of
% the first link remain dynamic coordinates. Therefore forward swimming, recoil
% and the response of passive joints still emerge from the LAEBT equations.
P = defaultParameters();
P = interactiveSetup(P);
validateParameters(P);

nJoint = P.n_link-1;
nq = P.n_link+2;

%% 2. Time integration
% With t directed head-to-tail, head-first translation is in the -t direction.
x0 = zeros(2*nq,1);
x0(nq+1) = -P.sim.initialForwardSpeed;
x0 = enforcePrescribedState(0,x0,P);

t = 0:P.sim.dt:P.sim.Tmax;
nt = numel(t);
X = zeros(2*nq,nt);
X(:,1) = x0;

F_LAEBT = zeros(2,nt);
F_resistive = zeros(2,nt);
M_LAEBT_head = zeros(1,nt);
condM = zeros(1,nt);
tauActive = zeros(nJoint,nt);   % actuator/muscular torque; zero at passive joints
thetaRel = zeros(nJoint,nt);
thetaRef = nan(nJoint,nt);

fprintf('\nSimulation mode: MIXED PRESCRIBED/PASSIVE KINEMATICS\n');
fprintf('Running multibody + LAEBT simulation (%d steps)...\n',nt-1);
for k = 1:nt-1
    [X(:,k+1),D] = rk4Step(t(k),X(:,k),P.sim.dt,P);
    F_LAEBT(:,k) = D.F_LAEBT;
    F_resistive(:,k) = D.F_resistive;
    M_LAEBT_head(k) = D.M_LAEBT_head;
    condM(k) = D.condM;
    tauActive(:,k) = D.tauActive;
    thetaRel(:,k) = D.thetaRel;
    thetaRef(:,k) = D.thetaRef;

    if any(~isfinite(X(:,k+1)))
        error('The state became non-finite at t = %.6f s.',t(k+1));
    end
    if max(abs(D.qdd)) > P.sim.abortAcceleration
        error(['Acceleration threshold exceeded at t = %.6f s. ', ...
               'Reduce dt or inspect the selected parameters.'],t(k));
    end
end

[~,D] = stateDerivative(t(end),X(:,end),P);
F_LAEBT(:,end) = D.F_LAEBT;
F_resistive(:,end) = D.F_resistive;
M_LAEBT_head(end) = D.M_LAEBT_head;
condM(end) = D.condM;
tauActive(:,end) = D.tauActive;
thetaRel(:,end) = D.thetaRel;
thetaRef(:,end) = D.thetaRef;

fprintf('Dynamics completed. Final head-first speed: %.3f m/s\n', ...
    -bodyAxialVelocity(X(:,end),P));
fprintf('Maximum mass-matrix condition number: %.3e\n',max(condM));

% No deformation/recoil split is introduced: all quantities are obtained
% directly from the complete multibody + LAEBT equations.
%
% Sign convention:
%   P_el  > 0 : passive elastic forces give energy back to the fish
%   P_k   > 0 : purely reactive/inertial loads give stored kinetic energy back
%   P_w   > 0 : net mechanical power is transferred from fish to fluid
%   P_mus > 0 : muscles/actuators supply mechanical power to the fish
%
% In this version P_w denotes the LAEBT power transferred to the fluid,
% EXCLUDING the drag contribution.

Pow = computeGeneralPowerTerms(t,X,P);
printGeneralPowerDiagnostics(t,Pow,P);
printStiffnessDiagnosticsGeneral(t,Pow,P);

%% 3. Point-vortex wake and animation
% The point-vortex wake is VISUAL post-processing only: it never feeds back
% into the fish dynamics, forces, or energetic calculations. The Biot-Savart
% roll-up is relatively expensive, so ask BEFORE building the wake. If the
% user skips it, no vortex calculation is performed at all.
showWake = questdlg(['The simulation is complete. Do you want to compute ', ...
    'the point-vortex wake with Biot-Savart roll-up and show the animation?'], ...
    'LAEBT fish - wake visualization', ...
    'Compute and show wake','Skip wake','Compute and show wake');

W = [];
if strcmp(showWake,'Compute and show wake')
    fprintf('Building point-vortex wake with Biot-Savart roll-up...\n');
    W = buildPointVortexWake(t,X,P);
    fprintf('Wake completed. Maximum circulation-balance error: %.3e m^2/s\n', ...
        max(abs(W.GammaTotal)));
    animateFishAndWake(W,P);
else
    fprintf('Wake calculation skipped.\n');
end

%% 4. Plots
plotSimulationResults(t,X,F_LAEBT,F_resistive,M_LAEBT_head, ...
    thetaRel,thetaRef,tauActive,Pow,W,P);

%% ========================================================================
% Local functions
% ========================================================================

function P = defaultParameters()

    P.n_link = 3;
    P.l_vec = [0.19,0.10,0.10];
    P.m_vec = [0.70,0.05,0.05];
    P.J_vec = P.m_vec.*P.l_vec.^2/12;

    P.geom.sNorm = [0,0.025,0.12,0.19,0.29,0.39]/0.39;
    P.geom.dRel = [0,0.080,0.10,0.070,0.030,0.090]/0.10;
    P.geom.dMax = 0.10;
    P.geom.s = P.geom.sNorm*sum(P.l_vec);
    P.geom.d = P.geom.dRel*P.geom.dMax;

    P.hydro.rho = 1000;
    P.hydro.nGauss = 5;

    P.hydro.Cn = 0.00;
    P.hydro.CdAxial = 0.35;
    P.hydro.useResistiveForce = P.hydro.CdAxial > 0 || P.hydro.Cn > 0;
    P.hydro.Afrontal = 0.003;

    P.joint.prescribed = [true,true]; % 1 = prescribed, 0 = passive/free
    P.joint.k = [0.00,0.05];
    P.joint.c = [0.004,0.006];
    P.joint.amp = [20,15]*pi/180;
    P.joint.freq = [1,1];
    P.joint.phase = [0,-60]*pi/180;
    P.joint.rampTime = 0.50;

    P.sim.dt = 1e-3;
    P.sim.Tmax = 8.0;
    P.sim.initialForwardSpeed = 0;
    P.sim.abortAcceleration = 2e4;

    P.wake.dtFactor = 5;
    P.wake.coreRadius = 0.010;
    P.wake.releaseOffset = 0.005;
    P.wake.CGamma = 1.00;
    P.wake.ambientVelocity = [0;0];
    P.wake.fadeTime = Inf;
    P.wake.maxAge = Inf;
    P.wake.maxVortices = Inf;

    P.plot.frameSkip = 2;
    P.plot.followFish = true;
    P.plot.xWindow = [-0.25,0.75];
    P.plot.zWindow = [-0.30,0.30];
    P.plot.vortexMarkerSize = 25;
end

function P = interactiveSetup(P)

    % ---- Body, drag and simulation ----
    prompt1 = { ...
        'Link lengths, head to tail [m] (space separated):', ...
        'Link masses, head to tail [kg] (space separated):', ...
        'Maximum cross-sectional span d_{max} [m]:', ...
        'Axial drag coefficient C_D (0 = no empirical drag):', ...
        'Simulation duration [s]:', ...
        'Integration time step [s]:', ...
        'Initial head-first speed [m/s]:'};
    defaults1 = {vec2str(P.l_vec),vec2str(P.m_vec),num2str(P.geom.dMax), ...
        num2str(P.hydro.CdAxial),num2str(P.sim.Tmax),num2str(P.sim.dt), ...
        num2str(P.sim.initialForwardSpeed)};
    a = inputdlg(prompt1,'LAEBT fish - body, drag and simulation',[1,74],defaults1);
    if ~isempty(a)
        l = parseNumericVector(a{1},'link lengths');
        m = parseNumericVector(a{2},'link masses');
        if numel(l) ~= numel(m)
            error('Link lengths and link masses must contain the same number of values.');
        end
        if numel(l) < 2
            error('At least two links are required.');
        end
        P.n_link = numel(l);
        P.l_vec = l(:).';
        P.m_vec = m(:).';
        P.J_vec = P.m_vec.*P.l_vec.^2/12;
        P.geom.dMax = str2double(a{3});
        P.geom.s = P.geom.sNorm*sum(P.l_vec);
        P.geom.d = P.geom.dRel*P.geom.dMax;
        P.hydro.CdAxial = str2double(a{4});
        P.hydro.useResistiveForce = P.hydro.CdAxial > 0 || P.hydro.Cn > 0;
        P.sim.Tmax = str2double(a{5});
        P.sim.dt = str2double(a{6});
        P.sim.initialForwardSpeed = str2double(a{7});
    end

    % ---- Prescribed/passive joints and gait ----
    nJ = P.n_link-1;
    k0 = resizeDefaultVector(P.joint.k,nJ);
    c0 = resizeDefaultVector(P.joint.c,nJ);
    amp0 = resizeDefaultVector(P.joint.amp*180/pi,nJ);
    prescribed0 = resizeDefaultVector(double(P.joint.prescribed),nJ) >= 0.5;
    if numel(P.joint.phase)>=2
        phaseLag0 = abs(P.joint.phase(2)-P.joint.phase(1))*180/pi;
    else
        phaseLag0 = 60;
    end

    prompt2 = { ...
        sprintf('Joint flags (%d joints): 1 = prescribed, 0 = passive/free:',nJ), ...
        sprintf('Passive joint stiffnesses [N m/rad] (%d joints):',nJ), ...
        sprintf('Passive joint damping [N m s/rad] (%d joints):',nJ), ...
        sprintf('Oscillation amplitudes [deg] (%d joints; passive values ignored):',nJ), ...
        'Oscillation frequency [Hz]:', ...
        'Phase lag between consecutive joints [deg] (positive = distal joint lags):', ...
        'Smooth startup time [s]:'};
    defaults2 = {vec2str(double(prescribed0)),vec2str(k0),vec2str(c0), ...
        vec2str(amp0),num2str(P.joint.freq(1)),num2str(phaseLag0), ...
        num2str(P.joint.rampTime)};
    a = inputdlg(prompt2,'LAEBT fish - joints and gait',[1,76],defaults2);
    if ~isempty(a)
        flags = expandVector(parseNumericVector(a{1},'joint flags'),nJ,'joint flags');
        if any(flags~=0 & flags~=1)
            error('Joint flags must contain only 0 (passive) or 1 (prescribed).');
        end
        P.joint.prescribed = logical(flags);
        P.joint.k = expandVector(parseNumericVector(a{2},'joint stiffness'),nJ,'joint stiffness');
        P.joint.c = expandVector(parseNumericVector(a{3},'joint damping'),nJ,'joint damping');
        ampDeg = expandVector(parseNumericVector(a{4},'joint amplitude'),nJ,'joint amplitude');
        freq = str2double(a{5});
        phaseLag = str2double(a{6})*pi/180;
        P.joint.amp = ampDeg*pi/180;
        P.joint.freq = freq*ones(1,nJ);
        P.joint.phase = -(0:nJ-1)*phaseLag;
        P.joint.rampTime = str2double(a{7});
    else
        P.joint.prescribed = prescribed0;
        P.joint.k = k0;
        P.joint.c = c0;
        P.joint.amp = amp0*pi/180;
        P.joint.freq = P.joint.freq(1)*ones(1,nJ);
        P.joint.phase = -(0:nJ-1)*phaseLag0*pi/180;
    end

    P.wake.dt = P.sim.dt*P.wake.dtFactor;
end

function validateParameters(P)
    nJ = P.n_link-1;
    if any(P.l_vec<=0) || any(P.m_vec<=0)
        error('All link lengths and masses must be positive.');
    end
    if any([P.sim.dt,P.sim.Tmax,P.geom.dMax]<=0)
        error('dt, simulation duration and d_max must be positive.');
    end
    if ~isfinite(P.hydro.CdAxial) || P.hydro.CdAxial < 0
        error('The axial drag coefficient C_D must be finite and non-negative.');
    end
    fields = {'k','c','amp','freq','phase'};
    for i=1:numel(fields)
        if numel(P.joint.(fields{i}))~=nJ
            error('P.joint.%s must have %d entries.',fields{i},nJ);
        end
    end
    if numel(P.joint.prescribed)~=nJ
        error('P.joint.prescribed must have %d entries.',nJ);
    end
    if abs(P.geom.s(end)-sum(P.l_vec))>1e-12
        error('The last geometry station must equal the total fish length.');
    end
end

function v = parseNumericVector(txt,name)
    v = sscanf(strrep(txt,',',' '),'%f').';
    if isempty(v) || any(~isfinite(v))
        error('Invalid numeric input for %s.',name);
    end
end

function v = expandVector(v,n,name)
    if isscalar(v)
        v = repmat(v,1,n);
    elseif numel(v)~=n
        error('%s must contain either 1 value or %d values.',name,n);
    else
        v = v(:).';
    end
end

function vout = resizeDefaultVector(v,n)
    v = v(:).';
    if numel(v)==n
        vout = v;
    elseif isscalar(v)
        vout = repmat(v,1,n);
    else
        vout = interp1(linspace(0,1,numel(v)),v,linspace(0,1,n),'linear');
    end
end

function s = vec2str(v)
    s = strtrim(sprintf('%.6g ',v));
end

function [xNext,D] = rk4Step(t,x,dt,P)
    k2 = stateDerivative(t+0.5*dt,x+0.5*dt*k1,P);
    k3 = stateDerivative(t+0.5*dt,x+0.5*dt*k2,P);
    k4 = stateDerivative(t+dt,x+dt*k3,P);
    xNext = x + dt*(k1+2*k2+2*k3+k4)/6;
    xNext = enforcePrescribedState(t+dt,xNext,P);
end

function [dxdt,D] = stateDerivative(t,x,P)
    nq = P.n_link+2;

    [q,dq,B,qShapeDDot,thetaRef,~] = prescribedFullState(t,x,P);

    [Mrigid,cRigid,tVec,nVec] = rigidBodyTerms(q,dq,P);
    [Madded,Qreactive0,Qresistive] = laebtTerms(q,dq,tVec,nVec,P);
    [Qelastic,Qdamping,tauElastic,tauDamping,thetaRel,omegaRel] = ...
        passiveJointForces(q,dq,P);

    M = Mrigid+Madded;
    Qpassive = Qelastic+Qdamping;

    Mred = B.'*M*B;
    rhsRed = B.'*(Qpassive+Qreactive0+Qresistive-cRigid-M*qShapeDDot);
    if rcond(Mred) < 1e-12
        error('Near-singular reduced mass matrix at t = %.6f s.',t);
    end
    ydd = Mred\rhsRed;
    qdd = B*ydd+qShapeDDot;
    dxdt = [dq;qdd];

    QjointRequired = M*qdd+cRigid-Qreactive0-Qresistive;
    QactiveRaw = QjointRequired-Qelastic-Qdamping;
    tauActive = generalizedToJointTorques(QactiveRaw,P);
    tauActive(~P.joint.prescribed(:)) = 0;
    Qactive = jointTorquesToGeneralized(tauActive,P);
    tauJoint = tauActive+tauElastic+tauDamping;
    Qjoint = jointTorquesToGeneralized(tauJoint,P);

    QreactiveActual = Qreactive0-Madded*qdd;

    if nargout > 1
        D.F_LAEBT = QreactiveActual(1:2);
        D.F_resistive = Qresistive(1:2);
        D.Q_LAEBT = QreactiveActual;
        D.Q_resistive = Qresistive;
        D.Q_joint = Qjoint;
        D.Qactive = Qactive;
        D.Qelastic = Qelastic;
        D.Qdamping = Qdamping;
        D.M_LAEBT_head = sum(QreactiveActual(3:end));

        D.thetaRel = thetaRel;
        D.thetaRef = thetaRef;
        D.tauJoint = tauJoint;
        D.tauActive = tauActive;
        D.qdd = qdd;
        D.condM = cond(Mred);
    end
end

function [M,c,tVec,nVec] = rigidBodyTerms(q,dq,P)
    n = P.n_link;
    nq = n+2;
    theta = q(3:end);
    omega = dq(3:end);
    [tVec,nVec] = linkFrames(theta);

    M = zeros(nq,nq);
    c = zeros(nq,1);

    for i = 1:n
        xi = 0.5*P.l_vec(i);
        J = pointJacobian(i,xi,nVec,P);
        aBias = pointBiasAcceleration(i,xi,omega,tVec,P);

        M = M+P.m_vec(i)*(J.'*J);
        M(2+i,2+i) = M(2+i,2+i)+P.J_vec(i);
        c = c+J.'*(P.m_vec(i)*aBias);
    end
end

function [Madded,Qreactive0,Qresistive] = laebtTerms(q,dq,tVec,nVec,P)
% Qreactive is the generalized force exerted BY THE FLUID ON THE FISH.

    n = P.n_link;
    nq = n+2;
    omega = dq(3:end);

    Madded = zeros(nq,nq);
    Qreactive0 = zeros(nq,1);
    Qresistive = zeros(nq,1);

    [zGauss,wGauss] = gaussLegendreRule(P.hydro.nGauss);
    sStart = 0;

    for i = 1:n
        li = P.l_vec(i);
        ti = tVec(i,:).';
        ni = nVec(i,:).';

        [J0,g0] = fluxAtPoint(i,0,sStart,dq,tVec,nVec,P);
        [J1,g1] = fluxAtPoint(i,li,sStart+li,dq,tVec,nVec,P);
        Qreactive0 = Qreactive0+J1.'*g1-J0.'*g0;

        for ig = 1:numel(zGauss)
            xi = 0.5*li*(zGauss(ig)+1);
            weight = 0.5*li*wGauss(ig);
            s = sStart+xi;

            J = pointJacobian(i,xi,nVec,P);
            v = J*dq;
            u = -ti.'*v;  % fluid relative to body, positive head-to-tail
            w =  ni.'*v;  % body relative to fluid, positive along n
            ma = addedMassPerLength(s,P);

            % Acceleration-dependent normal force -> added-mass matrix.
            Jn = J.'*ni;
            Madded = Madded+weight*ma*(Jn*Jn.');

            % Remaining part of -d/dt(m_a*w*n).
            aBias = pointBiasAcceleration(i,xi,omega,tVec,P);
            wDotBias = ni.'*aBias+omega(i)*u;
            fUnsteady0 = -ma*wDotBias*ni+ma*w*omega(i)*ti;
            Qreactive0 = Qreactive0+weight*(J.'*fUnsteady0);

            % Internal part of the spatial momentum flux after integration
            % by parts: -integral J_s'*g ds.
            Qreactive0(2+i) = Qreactive0(2+i)+weight*ma*w*u;

            % Optional empirical normal resistive force.
            if P.hydro.useResistiveForce && P.hydro.Cn > 0
                d = crossSectionDepth(s,P);
                fNormal = -0.5*P.hydro.rho*P.hydro.Cn*d*abs(w)*w*ni;
                Qresistive = Qresistive+weight*(J.'*fNormal);
            end
        end
        sStart = sStart+li;
    end

    % Simple axial drag applied at the first-link COM. 
    if P.hydro.useResistiveForce && P.hydro.CdAxial > 0
        i = 1;
        xi = 0.5*P.l_vec(1);
        ti = tVec(1,:).';
        J = pointJacobian(i,xi,nVec,P);
        v = J*dq;
        u = -ti.'*v;  % fluid relative to body, positive head-to-tail
        fAxial = 0.5*P.hydro.rho*P.hydro.CdAxial*P.hydro.Afrontal*abs(u)*u*ti;
        Qresistive = Qresistive+J.'*fAxial;
    end
end

function [J,g] = fluxAtPoint(i,xi,s,dq,tVec,nVec,P)
    ti = tVec(i,:).';
    ni = nVec(i,:).';
    J = pointJacobian(i,xi,nVec,P);
    v = J*dq;
    u = -ti.'*v;  % fluid relative to body, positive head-to-tail
    w =  ni.'*v;
    ma = addedMassPerLength(s,P);
    g = -ma*w*u*ni-0.5*ma*w^2*ti;
end

function [Qelastic,Qdamping,tauElastic,tauDamping,thetaRel,omegaRel] = ...
    passiveJointForces(q,dq,P)
    theta = q(3:end);
    omega = dq(3:end);
    thetaRel = theta(2:end)-theta(1:end-1);
    omegaRel = omega(2:end)-omega(1:end-1);
    tauElastic = -P.joint.k(:).*thetaRel;
    tauDamping = -P.joint.c(:).*omegaRel;
    Qelastic = jointTorquesToGeneralized(tauElastic,P);
    Qdamping = jointTorquesToGeneralized(tauDamping,P);
end

function Q = jointTorquesToGeneralized(tau,P)
% Positive tau_j acts positively on distal link j+1 and negatively on its
% proximal neighbour. Internal torques have zero resultant rigid-body force
% and zero resultant rigid rotation generalized force.
    Q = zeros(P.n_link+2,1);
    for j = 1:P.n_link-1
        Q(2+j) = Q(2+j)-tau(j);
        Q(2+j+1) = Q(2+j+1)+tau(j);
    end
end

function tau = generalizedToJointTorques(Q,P)

    nJ = P.n_link-1;
    S = zeros(P.n_link,nJ);
    for j = 1:nJ
        S(j,j) = -1;
        S(j+1,j) = 1;
    end
    tau = S\Q(3:end);
end

function tauShape = generalizedToShapeTorques(Q,P)

    nJ = P.n_link-1;
    Qtheta = Q(3:end);
    tauShape = zeros(nJ,1);
    for j = 1:nJ
        tauShape(j) = sum(Qtheta(j+1:end));
    end
end

function [thetaRef,omegaRef,alphaDDot] = jointReference(t,P)

    T = P.joint.rampTime;
    if T > 0
        e = exp(-(t/T)^2);
        ramp = 1-e;
        rampDot = 2*t/T^2*e;
        rampDDot = (2/T^2-4*t^2/T^4)*e;
    else
        ramp = 1;
        rampDot = 0;
        rampDDot = 0;
    end

    Omega = 2*pi*P.joint.freq(:);
    phase = P.joint.phase(:);
    amp = P.joint.amp(:);
    psi = Omega*t+phase;
    s = sin(psi);
    c = cos(psi);

    thetaRef = ramp*amp.*s;
    omegaRef = rampDot*amp.*s+ramp*amp.*Omega.*c;
    alphaDDot = rampDDot*amp.*s+2*rampDot*amp.*Omega.*c ...
               -ramp*amp.*Omega.^2.*s;
end

function [q,dq,B,qShapeDDot,alphaDisplay,alphaDotDisplay] = prescribedFullState(t,x,P)

    nq = P.n_link+2;
    nJ = P.n_link-1;
    qRaw = x(1:nq);
    dqRaw = x(nq+1:end);
    thetaRaw = qRaw(3:end);
    omegaRaw = dqRaw(3:end);
    [alphaRef,alphaDotRef,alphaDDotRef] = jointReference(t,P);
    prescribed = P.joint.prescribed(:);
    freeJ = find(~prescribed);

    B = zeros(nq,3+numel(freeJ));
    B(1,1)=1;
    B(2,2)=1;
    B(3:end,3)=1;  % rigid pitch theta_1 rotates every link
    for k = 1:numel(freeJ)
        j = freeJ(k);
        B(j+3:end,3+k)=1; % passive alpha_j rotates all distal links
    end

    alphaActual = zeros(nJ,1);
    alphaDotActual = zeros(nJ,1);
    for j = 1:nJ
        if prescribed(j)
            alphaActual(j)=alphaRef(j);
            alphaDotActual(j)=alphaDotRef(j);
        else
            alphaActual(j)=thetaRaw(j+1)-thetaRaw(j);
            alphaDotActual(j)=omegaRaw(j+1)-omegaRaw(j);
        end
    end

    q = qRaw;
    dq = dqRaw;
    q(3)=thetaRaw(1);
    dq(3)=omegaRaw(1);
    for i = 2:P.n_link
        q(2+i)=q(1+i)+alphaActual(i-1);
        dq(2+i)=dq(1+i)+alphaDotActual(i-1);
    end

    qShapeDDot = zeros(nq,1);
    for j = 1:nJ
        if prescribed(j)
            qShapeDDot(j+3:end)=qShapeDDot(j+3:end)+alphaDDotRef(j);
        end
    end

    alphaDisplay = alphaRef;
    alphaDotDisplay = alphaDotRef;
    alphaDisplay(~prescribed)=NaN;
    alphaDotDisplay(~prescribed)=NaN;
end

function x = enforcePrescribedState(t,x,P)
    nq = P.n_link+2;
    [q,dq] = prescribedFullState(t,x,P);
    x(1:nq)=q;
    x(nq+1:end)=dq;
end

function J = pointJacobian(i,xi,nVec,P)
    n = P.n_link;
    J = zeros(2,n+2);
    J(:,1:2) = eye(2);
    for j = 1:i-1
        J(:,2+j) = P.l_vec(j)*nVec(j,:).';
    end
    J(:,2+i) = xi*nVec(i,:).';
end

function aBias = pointBiasAcceleration(i,xi,omega,tVec,P)
    aBias = zeros(2,1);
    for j = 1:i-1
        aBias = aBias-P.l_vec(j)*omega(j)^2*tVec(j,:).';
    end
    aBias = aBias-xi*omega(i)^2*tVec(i,:).';
end

function [tVec,nVec] = linkFrames(theta)
    tVec = [cos(theta),sin(theta)];
    nVec = [-sin(theta),cos(theta)];
end

function d = crossSectionDepth(s,P)
    d = interp1(P.geom.s,P.geom.d,s,'linear','extrap');
    d = max(d,0);
end

function ma = addedMassPerLength(s,P)
% Equivalent circular/elliptic cross-flow added mass per unit length.
    d = crossSectionDepth(s,P);
    ma = P.hydro.rho*pi*d.^2/4;
end

function [z,w] = gaussLegendreRule(n)
% Small hard-coded rules avoid external dependencies.
    switch n
        case 2
            z = [-0.577350269189626; 0.577350269189626];
            w = [1;1];
        case 3
            z = [-0.774596669241483;0;0.774596669241483];
            w = [0.555555555555556;0.888888888888889;0.555555555555556];
        case 4
            z = [-0.861136311594053;-0.339981043584856; ...
                  0.339981043584856; 0.861136311594053];
            w = [0.347854845137454;0.652145154862546; ...
                 0.652145154862546;0.347854845137454];
        case 5
            z = [-0.906179845938664;-0.538469310105683;0; ...
                  0.538469310105683;0.906179845938664];
            w = [0.236926885056189;0.478628670499366; ...
                 0.568888888888889;0.478628670499366; ...
                 0.236926885056189];
        otherwise
            error('P.hydro.nGauss must be 2, 3, 4, or 5.');
    end
end

function W = buildPointVortexWake(t,X,P)
% Post-process the already-computed body trajectory.
    tWake = 0:P.wake.dt:t(end);
    if tWake(end) < t(end)-10*eps(t(end))
        tWake = [tWake,t(end)];
    end
    XWake = interp1(t(:),X.',tWake(:),'linear').';

    nw = numel(tWake);
    W.t = tWake;
    W.X = XWake;
    W.pos = cell(1,nw);
    W.gamma = cell(1,nw);
    W.tailPos = zeros(2,nw);
    W.GammaTailDipole = zeros(1,nw);
    W.GammaShed = zeros(1,nw);
    W.GammaWake = zeros(1,nw);
    W.GammaTotal = zeros(1,nw);

    pos = zeros(0,2);
    gamma = zeros(0,1);
    age = zeros(0,1);
    GammaTailDipoleOld = 0;

    sTE = sum(P.l_vec);
    dTE = crossSectionDepth(sTE,P);
    if dTE <= 0
        error('The wake model requires a positive trailing-edge depth d(L).');
    end

    for k = 1:nw
        if k > 1 && ~isempty(pos)
            dt = tWake(k)-tWake(k-1);

            % Midpoint advection with regularized mutual Biot-Savart velocity.

            v1 = biotSavartVelocity(pos,gamma,P.wake.coreRadius) ...
               +repmat(P.wake.ambientVelocity(:).',size(pos,1),1);
            posMid = pos+0.5*dt*v1;
            v2 = biotSavartVelocity(posMid,gamma,P.wake.coreRadius) ...
               +repmat(P.wake.ambientVelocity(:).',size(pos,1),1);
            pos = pos+dt*v2;
            age = age+dt;

            if isfinite(P.wake.fadeTime)
                gamma = gamma*exp(-dt/P.wake.fadeTime);
            end
        end

        [rTE,vTE,tTE,nTE] = trailingEdgeKinematics(XWake(:,k),P);
        wTE = nTE.'*vTE;

        GammaTailDipole = P.wake.CGamma*dTE*wTE;
        GammaNew = -(GammaTailDipole-GammaTailDipoleOld);
        GammaTailDipoleOld = GammaTailDipole;

        releasePos = rTE+P.wake.releaseOffset*tTE;
        pos = [pos;releasePos.']; 
        gamma = [gamma;GammaNew]; 
        age = [age;0];

        keep = age <= P.wake.maxAge;
        pos = pos(keep,:);
        gamma = gamma(keep);
        age = age(keep);
        if numel(gamma) > P.wake.maxVortices
            first = numel(gamma)-P.wake.maxVortices+1;
            pos = pos(first:end,:);
            gamma = gamma(first:end);
            age = age(first:end);
        end

        W.pos{k} = pos;
        W.gamma{k} = gamma;
        W.tailPos(:,k) = rTE;
        W.GammaTailDipole(k) = GammaTailDipole;
        W.GammaShed(k) = GammaNew;
        W.GammaWake(k) = sum(gamma);
        W.GammaTotal(k) = GammaTailDipole+sum(gamma);
    end
end

function velocity = biotSavartVelocity(pos,gamma,sigma)
    nv = size(pos,1);
    if nv < 2
        velocity = zeros(nv,2);
        return;
    end

    dx = pos(:,1)-pos(:,1).';
    dy = pos(:,2)-pos(:,2).';
    r2 = dx.^2+dy.^2;
    r2Safe = max(r2,eps);
    kernel = (1-exp(-r2/(2*sigma^2)))./r2Safe;
    kernel(1:nv+1:end) = 0;

    coefficient = kernel.*(gamma.'/(2*pi));
    velocity = [sum(-dy.*coefficient,2),sum(dx.*coefficient,2)];
end

function [rTE,vTE,tTE,nTE] = trailingEdgeKinematics(x,P)
    nq = P.n_link+2;
    q = x(1:nq);
    dq = x(nq+1:end);
    theta = q(3:end);
    [tVec,nVec] = linkFrames(theta);

    nodes = fishNodes(q,P);
    rTE = nodes(:,end);
    i = P.n_link;
    J = pointJacobian(i,P.l_vec(i),nVec,P);
    vTE = J*dq;
    tTE = tVec(end,:).';
    nTE = nVec(end,:).';
end

function nodes = fishNodes(q,P)
    theta = q(3:end);
    [tVec,~] = linkFrames(theta);
    nodes = zeros(2,P.n_link+1);
    nodes(:,1) = q(1:2);
    for i = 1:P.n_link
        nodes(:,i+1) = nodes(:,i)+P.l_vec(i)*tVec(i,:).';
    end
end

function Pow = computeGeneralPowerTerms(t,X,P)

    nq = P.n_link+2;
    nJ = P.n_link-1;
    nt = numel(t);
    dt = mean(diff(t));

    Tbody = zeros(1,nt);
    Tadded = zeros(1,nt);
    Ttot = zeros(1,nt);
    p = zeros(nq,nt);          % generalized kinetic momentum dT/ddq
    gradTq = zeros(nq,nt);     % partial derivative dT/dq

    QbodyI = zeros(nq,nt);     % Body-inertia load
    Qfluid = zeros(nq,nt);     % full fluid force on fish (LAEBT + drag)
    Qdrag = zeros(nq,nt);      % drag/resistive force only
    Qel = zeros(nq,nt);
    Qmus = zeros(nq,nt);
    Qdamp = zeros(nq,nt);

    PdragLoss = zeros(1,nt);     % positive = empirical drag dissipates energy
    PaccLong = zeros(1,nt);      % positive = body COM gains x-translation KE
    Elong = zeros(1,nt);         % body COM x-translation kinetic energy
    PTU = zeros(1,nt);           % useful LAEBT thrust power T*U

    A = relativeCoordinateMap(P); 
    ydot = zeros(nq,nt);

    for k = 1:nt
        q = X(1:nq,k);
        dq = X(nq+1:end,k);
        [~,D] = stateDerivative(t(k),X(:,k),P);

        [Mrigid,cRigid,tVec,nVec] = rigidBodyTerms(q,dq,P);
        [Madded,~,~] = laebtTerms(q,dq,tVec,nVec,P);
        Mtot = Mrigid+Madded;

        Tbody(k) = 0.5*dq.'*Mrigid*dq;
        Tadded(k) = 0.5*dq.'*Madded*dq;
        Ttot(k) = Tbody(k)+Tadded(k);
        p(:,k) = Mtot*dq;

        for iq = 3:nq
            h = 1e-6*max(1,abs(q(iq)));
            qp = q; qm = q;
            qp(iq) = qp(iq)+h;
            qm(iq) = qm(iq)-h;
            Tp = totalKineticEnergy(qp,dq,P);
            Tm = totalKineticEnergy(qm,dq,P);
            gradTq(iq,k) = (Tp-Tm)/(2*h);
        end

        QbodyI(:,k) = -(Mrigid*D.qdd+cRigid);
        Qfluid(:,k) = D.Q_LAEBT+D.Q_resistive;
        Qdrag(:,k) = D.Q_resistive;
        Qel(:,k) = D.Qelastic;
        Qmus(:,k) = D.Qactive;
        Qdamp(:,k) = D.Qdamping;
        ydot(:,k) = A\dq;

        PdragLoss(k) = -D.Q_resistive.'*dq;

        MbodyTotal = sum(P.m_vec);
        sumMv = zeros(2,1);
        sumMa = zeros(2,1);
        omega = dq(3:end);
        for ib = 1:P.n_link
            xi = 0.5*P.l_vec(ib);
            Jib = pointJacobian(ib,xi,nVec,P);
            vib = Jib*dq;
            aBiasIb = pointBiasAcceleration(ib,xi,omega,tVec,P);
            aib = Jib*D.qdd+aBiasIb;
            sumMv = sumMv+P.m_vec(ib)*vib;
            sumMa = sumMa+P.m_vec(ib)*aib;
        end
        VG = sumMv/MbodyTotal;
        AG = sumMa/MbodyTotal;
        Elong(k) = 0.5*MbodyTotal*VG(1)^2;
        PaccLong(k) = MbodyTotal*VG(1)*AG(1);

        thrustLAEBT = -D.F_LAEBT(1);
        Uforward = -VG(1);
        PTU(k) = thrustLAEBT*Uforward;
    end

    pdot = zeros(size(p));
    for iq = 1:nq
        pdot(iq,:) = timeDerivative(p(iq,:),dt);
    end
    Qk = gradTq-pdot;

    Pk = -timeDerivative(Ttot,dt);

    for k = 1:nt
        dq = X(nq+1:end,k);
        err = Pk(k)-Qk(:,k).'*dq;
        den = dq.'*dq;
        if den > 1e-14
            Qk(:,k) = Qk(:,k)+(err/den)*dq;
        end
    end

    QwTotalOut = Qk-QbodyI-Qfluid;
    QwLAEBTOut = QwTotalOut+Qdrag;

    Pel = sum(Qel.*X(nq+1:end,:),1);
    Pmus = sum(Qmus.*X(nq+1:end,:),1);
    Pdamp = sum(Qdamp.*X(nq+1:end,:),1);
    Pw = sum(QwLAEBTOut.*X(nq+1:end,:),1);
    PwTotal = sum(QwTotalOut.*X(nq+1:end,:),1);

    PkHorizontal = -PaccLong;
    PkVertical = Pk-PkHorizontal;

    PdampLoss = -Pdamp;
    Plost = PdragLoss+PdampLoss+Pw-PTU;

    QkY = A.'*Qk;
    QwY = A.'*QwLAEBTOut;
    QelY = A.'*Qel;
    QmusY = A.'*Qmus;
    QdampY = A.'*Qdamp;

    PkY = QkY.*ydot;
    PwY = QwY.*ydot;
    PelY = QelY.*ydot;
    PmusY = QmusY.*ydot;
    PdampY = QdampY.*ydot;

    Pow.P_el = Pel;
    Pow.P_k = Pk;
    Pow.P_k_vertical = PkVertical;
    Pow.P_k_horizontal = PkHorizontal;
    Pow.P_w = Pw;                       % LAEBT only, empirical drag excluded
    Pow.P_w_total = PwTotal;            % LAEBT + empirical drag (diagnostic)
    Pow.P_mus = Pmus;
    Pow.P_damp = Pdamp;                 % signed power exerted by damping on fish
    Pow.P_damp_loss = PdampLoss;        % positive structural dissipation
    Pow.P_drag = PdragLoss;             % positive empirical drag dissipation
    Pow.P_TU = PTU;                     % useful propulsive power
    Pow.P_lost = Plost;                 % drag + damping + wake loss
    Pow.P_acc_long = PaccLong;
    Pow.E_long = Elong;
    Pow.P_mus_positive = sum(max(PmusY(4:end,:),0),1);
    Pow.balanceResidual = Pmus+Pel+Pdamp+Pk-Pw-PdragLoss;
    Pow.groupedBalanceResidual = Pmus+Pel+Pk-PTU-Plost;

    Pow.E_body = Tbody;
    Pow.E_added = Tadded;
    Pow.E_k = Ttot;
    Pow.W_el = cumtrapz(t,Pel);
    Pow.W_k = cumtrapz(t,Pk);
    Pow.W_k_vertical = cumtrapz(t,PkVertical);
    Pow.W_k_horizontal = cumtrapz(t,PkHorizontal);
    Pow.W_w = cumtrapz(t,Pw);
    Pow.W_drag = cumtrapz(t,PdragLoss);
    Pow.W_damp_loss = cumtrapz(t,PdampLoss);
    Pow.W_TU = cumtrapz(t,PTU);
    Pow.W_lost = cumtrapz(t,Plost);
    Pow.W_mus = cumtrapz(t,Pmus);

    Pow.P_el_byJoint = PelY(4:end,:);
    Pow.P_k_byJoint = PkY(4:end,:);
    Pow.P_w_byJoint = PwY(4:end,:);
    Pow.P_mus_byJoint = PmusY(4:end,:);
    Pow.P_damp_byJoint = PdampY(4:end,:);
    Pow.P_k_rigid = sum(PkY(1:3,:),1);
    Pow.P_w_rigid = sum(PwY(1:3,:),1);

    Pow.P_k_from_coordinates = sum(PkY,1);
    Pow.P_w_from_coordinates = sum(PwY,1);
end

function T = totalKineticEnergy(q,dq,P)

    theta = q(3:end);
    [tVec,nVec] = linkFrames(theta);
    [Mrigid,~,~,~] = rigidBodyTerms(q,dq,P);
    [Madded,~,~] = laebtTerms(q,dq,tVec,nVec,P);
    T = 0.5*dq.'*(Mrigid+Madded)*dq;
end

function A = relativeCoordinateMap(P)

    nq = P.n_link+2;
    nJ = P.n_link-1;
    A = zeros(nq,nq);
    A(1,1) = 1;
    A(2,2) = 1;
    A(3:end,3) = 1;
    for j = 1:nJ
        A(3+j:end,3+j) = 1;
    end
end

function dy = timeDerivative(y,dt)

    y = y(:).';
    n = numel(y);
    dy = zeros(size(y));
    if n < 2
        return
    elseif n == 2
        dy(:) = (y(2)-y(1))/dt;
        return
    end
    dy(2:end-1) = (y(3:end)-y(1:end-2))/(2*dt);
    dy(1) = (-3*y(1)+4*y(2)-y(3))/(2*dt);
    dy(end) = (3*y(end)-4*y(end-1)+y(end-2))/(2*dt);
end

function printGeneralPowerDiagnostics(t,Pow,P)

    freq = P.joint.freq(P.joint.freq>0);
    if isempty(freq)
        return
    end
    Tcycle = 1/freq(1);
    if t(end)-t(1) < Tcycle
        return
    end
    t0 = t(end)-Tcycle;
    mask = t >= t0;
    tc = t(mask);
    if numel(tc) < 2
        return
    end
    meanfun = @(x) trapz(tc,x(mask))/(tc(end)-tc(1));
    fprintf('\n--- General power balance over the last cycle ---\n');
    fprintf('<P_el>  = %+.6g W\n',meanfun(Pow.P_el));
    fprintf('<P_k>   = %+.6g W   (must approach zero at periodic steady state)\n',meanfun(Pow.P_k));
    fprintf('<P_w>   = %+.6g W   (LAEBT fluid power, empirical drag excluded)\n',meanfun(Pow.P_w));
    fprintf('<P_drag>= %+.6g W   (empirical drag loss)\n',meanfun(Pow.P_drag));
    fprintf('<P_damp,loss> = %+.6g W\n',meanfun(Pow.P_damp_loss));
    fprintf('<T U>   = %+.6g W   (useful propulsive power)\n',meanfun(Pow.P_TU));
    fprintf('<P_lost>= %+.6g W   (drag + damping + P_w - T U)\n',meanfun(Pow.P_lost));
    fprintf('<P_mus> = %+.6g W\n',meanfun(Pow.P_mus));
    fprintf('RMS detailed power-balance residual = %.3e W\n', ...
        sqrt(mean(Pow.balanceResidual(mask).^2)));
    fprintf('RMS grouped power-balance residual  = %.3e W\n\n', ...
        sqrt(mean(Pow.groupedBalanceResidual(mask).^2)));
end

function printStiffnessDiagnosticsGeneral(t,Pow,P)

    nJ = size(Pow.P_mus_byJoint,1);
    tStart = max(P.joint.rampTime,0.5*P.sim.Tmax);
    mask = t >= tStart;
    if ~any(mask)
        mask = true(size(t));
        tStart = t(1);
    end
    PmusPositiveTotal = sum(max(Pow.P_mus_byJoint(:,mask),0),1);
    fprintf('--- Stiffness-optimization diagnostics (t >= %.3f s) ---\n',tStart);
    fprintf('Mean positive muscular power: %.6g W\n',mean(PmusPositiveTotal));
    for j = 1:nJ
        pk = Pow.P_k_byJoint(j,mask);
        pel = Pow.P_el_byJoint(j,mask);
        pmus = Pow.P_mus_byJoint(j,mask);
        rmsPk = sqrt(mean(pk.^2));
        rmsMismatch = sqrt(mean((pk+pel).^2));
        if rmsPk > eps
            relMismatch = rmsMismatch/rmsPk;
        else
            relMismatch = 0;
        end
        fprintf(['Joint %d: k = %.6g N m/rad | mean P_mus+ = %.6g W | ', ...
                 'RMS(P_k+P_el)/RMS(P_k) = %.4f'], ...
                 j,P.joint.k(j),mean(max(pmus,0)),relMismatch);
        if ~P.joint.prescribed(j)
            fprintf(' | passive: P_mus = 0 by construction');
        end
        fprintf('\n');
    end
    fprintf(['Optimization hint: minimize mean positive muscular power. ', ...
             'Use P_el ~ -P_k as the instantaneous reactive-cancellation ', ...
             'diagnostic, while P_w is the non-recoverable/exported fluid power.\n\n']);
end

function label = jointLabel(j,P)

    if P.joint.prescribed(j)
        label = sprintf('Joint %d (active/prescribed)',j);
    else
        label = sprintf('Joint %d (passive)',j);
    end
end

function u = bodyAxialVelocity(x,P)

    nq = P.n_link+2;
    q = x(1:nq);
    dq = x(nq+1:end);
    theta = q(3:end);
    [tVec,nVec] = linkFrames(theta);
    J = pointJacobian(1,0.5*P.l_vec(1),nVec,P);
    u = tVec(1,:)*(J*dq);
end

function plotSimulationResults(t,X,F_LAEBT,Fres,M_LAEBT_head, ...
    thetaRel,thetaRef,tauActive,Pow,W,P)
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

    % ---- Figure 6: fully decomposed power and cumulative energy ----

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

    % ---- Figure 7: grouped energetic interpretation ----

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


function animateFishAndWake(W,P)

    gammaScale = max(abs(W.GammaShed));
    if gammaScale < eps
        gammaScale = 1;
    end

    % Maximum number of vortices present in any frame.  Keep at least one
    % scatter slot so the graphics object always exists.
    nVortMax = 0;
    for kk = 1:numel(W.pos)
        nVortMax = max(nVortMax,size(W.pos{kk},1));
    end
    nVortMax = max(nVortMax,1);

    fig = figure('Name','LAEBT fish with visual point-vortex wake', ...
                 'NumberTitle','off');
    ax = axes('Parent',fig);
    hold(ax,'on');

    hFish = plot(ax,nan,nan,'k-o','LineWidth',4,'MarkerFaceColor','k');
    hTail = plot(ax,nan,nan,'ks','MarkerFaceColor','w');

    xV = nan(nVortMax,1);
    zV = nan(nVortMax,1);
    cV = zeros(nVortMax,1);
    hVort = scatter(ax,xV,zV,P.plot.vortexMarkerSize,cV,'filled');

    xlabel(ax,'$x$ [m]');
    ylabel(ax,'$z$ [m]');
    title(ax,'Point-vortex wake: colour represents circulation $\\Gamma$');
    colormap(ax,blueWhiteRed(256));
    colorbar(ax);
    clim(ax,[-gammaScale,gammaScale]);

    % Fixed vertical window.  The horizontal window follows the fish head in
    % GLOBAL x coordinates.  Avoid axis equal; use a fixed plot-box aspect ratio
    % so changing XLim does not force repeated camera reconstruction.
    set(ax,'YLim',P.plot.zWindow,'YLimMode','manual','XLimMode','manual');
    xSpan = diff(P.plot.xWindow);
    zSpan = diff(P.plot.zWindow);
    pbaspect(ax,[xSpan zSpan 1]);

    q0 = W.X(1:P.n_link+2,1);
    nodes0 = fishNodes(q0,P);
    set(ax,'XLim',nodes0(1,1)+P.plot.xWindow);
    drawnow;

    for k = 1:P.plot.frameSkip:numel(W.t)
        if ~isgraphics(fig) || ~isgraphics(ax)
            return
        end

        q = W.X(1:P.n_link+2,k);
        nodes = fishNodes(q,P);
        pos = W.pos{k};
        gamma = W.gamma{k};

        set(hFish,'XData',nodes(1,:),'YData',nodes(2,:));
        set(hTail,'XData',nodes(1,end),'YData',nodes(2,end));

        xV(:) = nan;
        zV(:) = nan;
        cV(:) = 0;
        nv = size(pos,1);
        if nv > 0
            xV(1:nv) = pos(:,1);
            zV(1:nv) = pos(:,2);
            cV(1:nv) = gamma(:);
        end
        set(hVort,'XData',xV,'YData',zV,'CData',cV);

        if P.plot.followFish
            set(ax,'XLim',nodes(1,1)+P.plot.xWindow);
        end

        set(fig,'Name',sprintf('LAEBT wake | t = %.2f s | circulation balance = %.2e m^2/s', ...
            W.t(k),W.GammaTotal(k)));

        drawnow limitrate nocallbacks;
        pause(0.01);
    end
end

function cmap = blueWhiteRed(n)
    if nargin < 1
        n = 256;
    end
    nHalf = floor(n/2);
    r1 = linspace(0,1,nHalf).';
    g1 = linspace(0,1,nHalf).';
    b1 = ones(nHalf,1);
    r2 = ones(n-nHalf,1);
    g2 = linspace(1,0,n-nHalf).';
    b2 = linspace(1,0,n-nHalf).';
    cmap = [r1,g1,b1;r2,g2,b2];
end
