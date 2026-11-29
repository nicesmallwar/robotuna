%[text] # Multibody dynamics, LAEBT forces and energetic analysis
%[text] This Live Function contains the core numerical model. Prescribed relative joint angles are exact kinematic constraints; passive joints and the global rigid-body motion are solved dynamically.
function [sim,Pow] = laebtRunSimulation(P)
%LAEBTRUNSIMULATION Integrate the free-swimming multibody + LAEBT model.
% Prescribed relative joint angles are treated as exact kinematic constraints;
% passive joints and the rigid-body translation/heave/pitch remain dynamic.

nJoint = P.n_link-1;
nq = P.n_link+2;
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
tauActive = zeros(nJoint,nt);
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
fprintf('Dynamics completed. Final head-first speed: %.3f m/s\n',-bodyAxialVelocity(X(:,end),P));
fprintf('Maximum mass-matrix condition number: %.3e\n',max(condM));
Pow = computeGeneralPowerTerms(t,X,P);
printGeneralPowerDiagnostics(t,Pow,P);
printStiffnessDiagnosticsGeneral(t,Pow,P);
sim = struct('t',t,'X',X,'F_LAEBT',F_LAEBT,'F_resistive',F_resistive, ...
    'M_LAEBT_head',M_LAEBT_head,'condM',condM,'tauActive',tauActive, ...
    'thetaRel',thetaRel,'thetaRef',thetaRef);
end

%%
%[text] ## Numerical time integration
%[text] The state is $\mathbf x=[\mathbf q^T\;\dot{\mathbf q}^T]^T$. One time step is advanced with the classical fourth-order Runge--Kutta rule,
%[text]{"align":"center"} $\displaystyle \mathbf x_{k+1}=\mathbf x_k+\frac{\Delta t}{6}\left(\mathbf k_1+2\mathbf k_2+2\mathbf k_3+\mathbf k_4\right).$
%[text] Every intermediate evaluation is reconstructed on the exact prescribed-joint constraint manifold and the final state is projected back onto it to remove numerical drift.
function [xNext,D] = rk4Step(t,x,dt,P)
% Classical fourth-order Runge-Kutta. Every intermediate
% derivative is evaluated on the exact kinematic constraint manifold, and the
% final state is projected back onto that manifold to remove numerical drift.
    [k1,D] = stateDerivative(t,x,P);
    k2 = stateDerivative(t+0.5*dt,x+0.5*dt*k1,P);
    k3 = stateDerivative(t+0.5*dt,x+0.5*dt*k2,P);
    k4 = stateDerivative(t+dt,x+dt*k3,P);
    xNext = x + dt*(k1+2*k2+2*k3+k4)/6;
    xNext = enforcePrescribedState(t+dt,xNext,P);
end

%%
%[text] ## Equation of motion with prescribed and passive joints
%[text] The complete mass matrix contains rigid-body and LAEBT added-mass contributions,
%[text]{"align":"center"} $\displaystyle \mathbf M=\mathbf M_b+\mathbf M_a.$
%[text] The full coordinates are written as
%[text]{"align":"center"} $\displaystyle \mathbf q=\mathbf B\mathbf y+\mathbf q_s(t),\qquad \ddot{\mathbf q}=\mathbf B\ddot{\mathbf y}+\ddot{\mathbf q}_s(t),$
%[text] where $\mathbf y$ contains the rigid motion and every passive joint coordinate. Projection with $\mathbf B^T$ eliminates the unknown torques enforcing the prescribed joints:
%[text]{"align":"center"} $\displaystyle \mathbf B^T\mathbf M\mathbf B\,\ddot{\mathbf y}=\mathbf B^T\left(\mathbf Q_{pass}+\mathbf Q_{R,0}+\mathbf Q_{drag}-\mathbf c_b-\mathbf M\ddot{\mathbf q}_s\right).$
%[text] Once the free accelerations are known, the active torque required to enforce each prescribed joint is reconstructed from the complete equation. Passive joints have $\tau_{mus}=0$ by construction.
function [dxdt,D] = stateDerivative(t,x,P)
    nq = P.n_link+2;

    % Prescribed relative angles are exact constraints, while passive joints
    % remain genuine dynamic degrees of freedom.
    [q,dq,B,qShapeDDot,thetaRef,~] = prescribedFullState(t,x,P);

    [Mrigid,cRigid,tVec,nVec] = rigidBodyTerms(q,dq,P);
    [Madded,Qreactive0,Qresistive] = laebtTerms(q,dq,tVec,nVec,P);
    [Qelastic,Qdamping,tauElastic,tauDamping,thetaRel,omegaRel] = ...
        passiveJointForces(q,dq,P);

    M = Mrigid+Madded;
    Qpassive = Qelastic+Qdamping;

    % q = B*y + q_shape(t). y contains rigid motion plus every PASSIVE
    % relative joint coordinate. Projection with B' removes constraint
    % torques only at the prescribed joints.
    Mred = B.'*M*B;
    rhsRed = B.'*(Qpassive+Qreactive0+Qresistive-cRigid-M*qShapeDDot);
    if rcond(Mred) < 1e-12
        error('Near-singular reduced mass matrix at t = %.6f s.',t);
    end
    ydd = Mred\rhsRed;
    qdd = B*ydd+qShapeDDot;
    dxdt = [dq;qdd];

    % Constraint torques required at the prescribed joints. Passive joints
    % have no actuator: their muscular torque is exactly zero.
    QjointRequired = M*qdd+cRigid-Qreactive0-Qresistive;
    QactiveRaw = QjointRequired-Qelastic-Qdamping;
    tauActive = generalizedToJointTorques(QactiveRaw,P);
    tauActive(~P.joint.prescribed(:)) = 0;
    Qactive = jointTorquesToGeneralized(tauActive,P);
    tauJoint = tauActive+tauElastic+tauDamping;
    Qjoint = jointTorquesToGeneralized(tauJoint,P);

    % Recover actual LAEBT force after moving added-mass acceleration terms
    % to the left-hand side of the equations of motion.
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

%%
%[text] ## Rigid-body mass matrix
%[text] This part is standard multibody dynamics and is not derived in detail in class. For link $i$,
%[text]{"align":"center"} $\displaystyle \mathbf v_{G_i}=\mathbf J_i(\mathbf q)\dot{\mathbf q},$
%[text] and
%[text]{"align":"center"} $\displaystyle T_b=\sum_{i=1}^{N}\left(\frac12m_i\mathbf v_{G_i}^{T}\mathbf v_{G_i}+\frac12I_i\dot\theta_i^2\right).$
%[text] Applying Lagrange equations,
%[text]{"align":"center"} $\displaystyle \frac{d}{dt}\left(\frac{\partial T_b}{\partial\dot q_r}\right)-\frac{\partial T_b}{\partial q_r}=Q_r,$
%[text] gives
%[text]{"align":"center"} $\displaystyle \mathbf M_b(\mathbf q)=\sum_i m_i\mathbf J_i^T\mathbf J_i+\sum_i I_i\mathbf e_{\theta_i}\mathbf e_{\theta_i}^{T}.$
%[text] The vector $\mathbf c_b$ collects the velocity-quadratic bias terms. The code obtains it directly from the bias acceleration of each link centre of mass, avoiding an explicit Christoffel-symbol implementation.
function [M,c,tVec,nVec] = rigidBodyTerms(q,dq,P)
% Exact mass matrix and velocity-quadratic bias for serial planar rods with
% absolute link angles. This preserves the multibody architecture of the old
% model while avoiding hand-written centrifugal-index expressions.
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

%%
%[text] ## Large-Amplitude Elongated-Body Theory
%[text] The local tangent is directed from head to tail. With the undisturbed fluid at rest, the body-point velocity is decomposed as
%[text]{"align":"center"} $\displaystyle \mathbf v=-u\hat{\mathbf t}+w\hat{\mathbf n}.$
%[text] For an equivalent circular section,
%[text]{"align":"center"} $\displaystyle m_a(s)=\rho\frac{\pi d^2(s)}{4}.$
%[text] The reactive LAEBT force per unit length is
%[text]{"align":"center"} $\displaystyle \mathbf f_R=-\frac{\partial}{\partial t}\left(m_aw\hat{\mathbf n}\right)-\frac{\partial}{\partial s}\left(m_auw\hat{\mathbf n}+\frac12m_aw^2\hat{\mathbf t}\right).$
%[text] Generalized forces follow from virtual work,
%[text]{"align":"center"} $\displaystyle \mathbf Q_R=\int_0^L\mathbf J^T(s)\mathbf f_R(s)\,ds.$
%[text] The part proportional to $\ddot{\mathbf q}$ is moved to the left-hand side and assembled into
%[text]{"align":"center"} $\displaystyle \mathbf M_a=\int_0^L m_a(s)\left[\hat{\mathbf n}^T\mathbf J(s)\right]^T\left[\hat{\mathbf n}^T\mathbf J(s)\right]ds.$
%[text] The spatial momentum-flux derivative is integrated by parts separately on each rigid link. This preserves the conservative LAEBT form even though the tangent changes discontinuously at the hinges.
function [Madded,Qreactive0,Qresistive] = laebtTerms(q,dq,tVec,nVec,P)
% Qreactive is the generalized force exerted BY THE FLUID ON THE FISH.
% With v_body=-u*t+w*n (undisturbed fluid at rest), this implements
%   f_R = -d_t(m_a*w*n) - d_s(m_a*u*w*n + 1/2*m_a*w^2*t),
% exactly as in the lecture derivation.
% Assemble LAEBT in the form
%   (Mrigid+Madded) qdd = Qreactive0+Qother-cRigid.
%
% Spatial fluxes are integrated by parts on each link:
%   integral J'*d(g)/ds ds = [J'*g]_start^end-integral J_s'*g ds,
% with g = -(m_a*u*w*n + 1/2*m_a*w^2*t).
% For a rigid straight link, only the theta_i column of J_s is nonzero and
% n'*g = -m_a*w*u.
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

    % Simple axial drag applied at the first-link COM. This represents the
    % drag that a purely reactive elongated-body model intentionally omits.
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

%%
%[text] ## Passive elasticity and damping
%[text] For each relative joint coordinate,
%[text]{"align":"center"} $\displaystyle \tau_{el,j}=-k_j\alpha_j,\qquad \tau_{damp,j}=-c_j\dot\alpha_j.$
%[text] Elastic torque is conservative. Damping is retained because it regularizes the passive motion and represents structural dissipation that must ultimately be supplied by the active joints.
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
% Inverse of jointTorquesToGeneralized for an internal generalized-force
% vector. Least squares is used to absorb roundoff-level projection residuals.
    nJ = P.n_link-1;
    S = zeros(P.n_link,nJ);
    for j = 1:nJ
        S(j,j) = -1;
        S(j+1,j) = 1;
    end
    tau = S\Q(3:end);
end

function tauShape = generalizedToShapeTorques(Q,P)
% Generalized force conjugate to the relative joint angles alpha_j.
% With absolute link angles theta_i, alpha_j changes every distal angle
% theta_{j+1},...,theta_N by the same amount. Therefore the generalized
% torque associated with alpha_j is the sum of all distal angular forces.
    nJ = P.n_link-1;
    Qtheta = Q(3:end);
    tauShape = zeros(nJ,1);
    for j = 1:nJ
        tauShape(j) = sum(Qtheta(j+1:end));
    end
end

%%
%[text] ## Prescribed travelling-wave-like gait
%[text] The prescribed relative-angle law is
%[text]{"align":"center"} $\displaystyle \alpha_j(t)=A_j r(t)\sin(\omega_j t+\phi_j),$
%[text] with analytical first and second derivatives. The smooth ramp $r(t)$ prevents an impulsive start of the prescribed kinematics.
function [thetaRef,omegaRef,alphaDDot] = jointReference(t,P)
% Smooth travelling-wave-like relative joint kinematics.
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

%%
%[text] ## Reconstruction of the constrained full state
%[text] The independent coordinates are the two head translations, the absolute head angle and all passive relative joint angles. Prescribed relative angles are inserted from the gait law and the constant transformation matrix $\mathbf B$ maps the free coordinates into the full absolute-angle representation.
function [q,dq,B,qShapeDDot,alphaDisplay,alphaDotDisplay] = prescribedFullState(t,x,P)
% Mixed prescribed/passive coordinate map.
% Free reduced coordinates are [x_head,z_head,theta_1,alpha_passive...].
% A prescribed relative angle contributes to q_shape(t); a passive relative
% angle remains in B*y and is therefore solved dynamically.
    nq = P.n_link+2;
    nJ = P.n_link-1;
    qRaw = x(1:nq);
    dqRaw = x(nq+1:end);
    thetaRaw = qRaw(3:end);
    omegaRaw = dqRaw(3:end);
    [alphaRef,alphaDotRef,alphaDDotRef] = jointReference(t,P);
    prescribed = P.joint.prescribed(:);
    freeJ = find(~prescribed);

    % Constant mapping from reduced free coordinates to absolute link angles.
    B = zeros(nq,3+numel(freeJ));
    B(1,1)=1;
    B(2,2)=1;
    B(3:end,3)=1;  % rigid pitch theta_1 rotates every link
    for k = 1:numel(freeJ)
        j = freeJ(k);
        B(j+3:end,3+k)=1; % passive alpha_j rotates all distal links
    end

    % Recover the actual relative angles. Prescribed joints use the reference;
    % passive joints retain their current dynamic state.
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

    % Only prescribed relative accelerations enter the imposed shape term.
    qShapeDDot = zeros(nq,1);
    for j = 1:nJ
        if prescribed(j)
            qShapeDDot(j+3:end)=qShapeDDot(j+3:end)+alphaDDotRef(j);
        end
    end

    % References are displayed only where a kinematic constraint exists.
    alphaDisplay = alphaRef;
    alphaDotDisplay = alphaDotRef;
    alphaDisplay(~prescribed)=NaN;
    alphaDotDisplay(~prescribed)=NaN;
end

function x = enforcePrescribedState(t,x,P)
% Project only the prescribed relative coordinates back onto the constraint
% manifold. Passive relative angles and all rigid-body coordinates remain free.
    nq = P.n_link+2;
    [q,dq] = prescribedFullState(t,x,P);
    x(1:nq)=q;
    x(nq+1:end)=dq;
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

function aBias = pointBiasAcceleration(i,xi,omega,tVec,P)
% Jdot*dq at a material point, i.e. its acceleration when qdd=0.
    aBias = zeros(2,1);
    for j = 1:i-1
        aBias = aBias-P.l_vec(j)*omega(j)^2*tVec(j,:).';
    end
    aBias = aBias-xi*omega(i)^2*tVec(i,:).';
end

function [tVec,nVec] = linkFrames(theta)
% Rows contain tangent and normal vectors of each link.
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


%%
%[text] ## General power decomposition
%[text] The energetic terms are evaluated from the same complete equations used in the dynamics; deformation and recoil are not separated. The total reactive kinetic energy is
%[text]{"align":"center"} $\displaystyle T_k=\frac12\dot{\mathbf q}^{T}(\mathbf M_b+\mathbf M_a)\dot{\mathbf q},$
%[text] and the corresponding inertial/reactive load power is
%[text]{"align":"center"} $\displaystyle P_k=-\frac{dT_k}{dt}.$
%[text] Elastic, damping and active powers are obtained directly from generalized force times generalized velocity:
%[text]{"align":"center"} $\displaystyle P_{el}=\mathbf Q_{el}^{T}\dot{\mathbf q},\quad P_{damp}=\mathbf Q_{damp}^{T}\dot{\mathbf q},\quad P_{mus}=\mathbf Q_{active}^{T}\dot{\mathbf q}.$
%[text] $P_w$ denotes the LAEBT power transferred from the fish to the fluid, while the empirical drag loss is kept separate. The detailed bookkeeping satisfies
%[text]{"align":"center"} $\displaystyle P_{mus}+P_{el}+P_k+P_{damp}-P_w-P_{drag}=0.$
%[text] To expose the acceleration transient, the code also separates the longitudinal centre-of-mass contribution
%[text]{"align":"center"} $\displaystyle P_{k,x}=-\frac{d}{dt}\left(\frac12 M V_{Gx}^2\right),\qquad P_{k,\perp}=P_k-P_{k,x}.$
%[text] Finally, the useful propulsive power is $TU$, and the grouped loss displayed in the figures is
%[text]{"align":"center"} $\displaystyle P_{lost}=P_{drag}+P_{damp,loss}+P_w-TU.$
function Pow = computeGeneralPowerTerms(t,X,P)
% General energetic decomposition matching the lecture notation.
%
% The complete generalized coordinates are q=[x_H,z_H,theta_1,...,theta_N].
% No kinematic split between deformation and recoil is used.
%
% Stored kinetic energy:
%   T_k = T_body + T_added = 1/2*dq'*(M_body+M_added)*dq
%
% Purely reactive/inertial load power:
%   P_k = -d(T_k)/dt
%
% Let Q_I,b be the D'Alembert body-inertia load. LAEBT and empirical
% drag are kept separate here. P_w denotes only the LAEBT power exported to
% the fluid, consistently with the lecture notation; empirical drag is
% reported separately as P_drag >= 0.
%
% With signed damping power P_damp <= 0, the exact bookkeeping balance is
%   P_mus + P_el + P_damp + P_k - P_w - P_drag = 0.
%
% For the per-joint plots, the same general equations are expressed in the
% coordinate set y=[x_H,z_H,theta_H,alpha_1,...,alpha_(N-1)]. The joint terms
% are coordinate contributions, not a separate deformation/recoil model.

    nq = P.n_link+2;
    nJ = P.n_link-1;
    nt = numel(t);
    dt = mean(diff(t));

    Tbody = zeros(1,nt);
    Tadded = zeros(1,nt);
    Ttot = zeros(1,nt);
    p = zeros(nq,nt);          % generalized kinetic momentum dT/ddq
    gradTq = zeros(nq,nt);     % partial derivative dT/dq

    QbodyI = zeros(nq,nt);     % D'Alembert body-inertia load
    Qfluid = zeros(nq,nt);     % full fluid force on fish (LAEBT + drag)
    Qdrag = zeros(nq,nt);      % empirical drag/resistive force only
    Qel = zeros(nq,nt);
    Qmus = zeros(nq,nt);
    Qdamp = zeros(nq,nt);

    % Additional terms used to expose the detailed energy budget. Empirical
    % drag is kept separate from the lecture P_w. The longitudinal COM term
    % is later separated from the total conservative kinetic-load power P_k.
    PdragLoss = zeros(1,nt);     % positive = empirical drag dissipates energy
    PaccLong = zeros(1,nt);      % positive = body COM gains x-translation KE
    Elong = zeros(1,nt);         % body COM x-translation kinetic energy
    PTU = zeros(1,nt);           % useful LAEBT thrust power T*U

    A = relativeCoordinateMap(P); % q = A*y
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

        % Natural Lagrangian coordinate decomposition of the conservative
        % kinetic load. This finite difference is used only for diagnostic
        % per-coordinate powers; the global P_k below is obtained directly
        % from -dTtot/dt.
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

        % Empirical drag/resistive power. Q_resistive is the force exerted
        % BY the fluid ON the fish, hence the minus sign makes P_drag > 0
        % when mechanical energy is dissipated into the fluid.
        PdragLoss(k) = -D.Q_resistive.'*dq;

        % Power associated with the increase of the BODY longitudinal
        % translational kinetic energy.  The reference swimming direction is
        % the inertial x axis, so E_long = 1/2*M*V_Gx^2.  This is a diagnostic
        % component of P_k and is useful during the acceleration transient.
        % It is not an additional term in the global power balance.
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

        % Useful propulsive power T*U, using the fixed swimming x direction
        % adopted in the lecture derivation. Head-first swimming is -x, hence
        % T=-F_LAEBT,x and U=-V_Gx are positive during nominal forward motion.
        thrustLAEBT = -D.F_LAEBT(1);
        Uforward = -VG(1);
        PTU(k) = thrustLAEBT*Uforward;
    end

    % Conservative kinetic generalized load Q_k = dT/dq-d/dt(dT/ddq).
    pdot = zeros(size(p));
    for iq = 1:nq
        pdot(iq,:) = timeDerivative(p(iq,:),dt);
    end
    Qk = gradTq-pdot;

    % Total conservative kinetic-load power of body + added mass. Unlike the
    % simplified steady-U slide derivation, this also contains any change of
    % longitudinal swimming kinetic energy; that contribution is split below.
    Pk = -timeDerivative(Ttot,dt);

    % Numerical finite differentiation above gives a tiny power mismatch in
    % Qk. Correct only that numerical projection so Qk'*dq equals the scalar
    % energy derivative exactly at each sample. This does not alter dynamics.
    for k = 1:nt
        dq = X(nq+1:end,k);
        err = Pk(k)-Qk(:,k).'*dq;
        den = dq.'*dq;
        if den > 1e-14
            Qk(:,k) = Qk(:,k)+(err/den)*dq;
        end
    end

    % The full exported-fluid bookkeeping vector contains LAEBT + empirical
    % drag. Adding Qdrag back removes the empirical-drag contribution and
    % recovers P_w in the lecture sense (LAEBT only).
    QwTotalOut = Qk-QbodyI-Qfluid;
    QwLAEBTOut = QwTotalOut+Qdrag;

    Pel = sum(Qel.*X(nq+1:end,:),1);
    Pmus = sum(Qmus.*X(nq+1:end,:),1);
    Pdamp = sum(Qdamp.*X(nq+1:end,:),1);
    Pw = sum(QwLAEBTOut.*X(nq+1:end,:),1);
    PwTotal = sum(QwTotalOut.*X(nq+1:end,:),1);

    % Split P_k into the longitudinal COM contribution and the remainder.
    % P_k,x is negative while forward translational kinetic energy increases.
    % P_k,perp contains all remaining oscillatory/reactive storage (heave,
    % pitch/recoil, shape motion and added-mass effects) without separating
    % deformation and recoil.
    PkHorizontal = -PaccLong;
    PkVertical = Pk-PkHorizontal;

    PdampLoss = -Pdamp;
    Plost = PdragLoss+PdampLoss+Pw-PTU;

    % Coordinate-resolved powers in y=[x,z,theta_head,alpha_1,...].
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

    % Useful internal consistency checks.
    Pow.P_k_from_coordinates = sum(PkY,1);
    Pow.P_w_from_coordinates = sum(PwY,1);
end

function T = totalKineticEnergy(q,dq,P)
% Kinetic energy of fish body plus local added-mass cross-flow field.
    theta = q(3:end);
    [tVec,nVec] = linkFrames(theta);
    [Mrigid,~,~,~] = rigidBodyTerms(q,dq,P);
    [Madded,~,~] = laebtTerms(q,dq,tVec,nVec,P);
    T = 0.5*dq.'*(Mrigid+Madded)*dq;
end

function A = relativeCoordinateMap(P)
% Constant map q=A*y with
% y=[x_H,z_H,theta_head,alpha_1,...,alpha_(N-1)].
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
% Second-order centered finite difference in the interior; one-sided ends.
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

%%
%[text] ## Cycle-averaged diagnostics
%[text] When at least one complete gait cycle is available, the last cycle is used to print the mean power terms and the residuals of both the detailed and grouped energy balances.
function printGeneralPowerDiagnostics(t,Pow,P)
% Report the four lecture powers over the last complete gait period.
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

%%
%[text] ## Passive-stiffness diagnostic
%[text] A useful passive stiffness makes elastic power oppose the oscillatory reactive power. The code therefore reports the mismatch between $P_{el,j}$ and $-P_{k,j}$ together with the mean positive muscular power,
%[text]{"align":"center"} $\displaystyle \overline P_{mus}^{+}=\left\langle\sum_j\max(P_{mus,j},0)\right\rangle.$
function printStiffnessDiagnosticsGeneral(t,Pow,P)
% Manual stiffness-optimization diagnostics using the lecture quantities.
% Mean positive muscular power is the energetic objective. The comparison
% P_el,j ~ -P_k,j indicates how well passive elasticity balances the
% coordinate-resolved purely reactive/inertial load at each joint.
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

