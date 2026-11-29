%[text] # Point-vortex wake reconstruction
%[text] This function is a **post-processing visualization model**. The fish trajectory is already known when the function is called, and the vortices never feed back into the LAEBT dynamics.
function W = laebtBuildPointVortexWake(t,X,P)
% Post-process the already-computed body trajectory. No wake quantity enters
% stateDerivative, so wake changes cannot alter the fish motion.
%%
%[text] ## Wake time grid
%[text] The body trajectory is interpolated onto a coarser wake time grid. This reduces the number of vortices while preserving the original multibody solution.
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
            % This O(N_v^2) roll-up is computed only when the user explicitly
            % requests the wake; it never affects fish dynamics or energetics.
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

        %%
%[text] ## Trailing-edge shedding
%[text] The trailing-edge cross-flow velocity is $w_{TE}=\hat{\mathbf n}_{TE}^{T}\mathbf v_{TE}$. The visualization uses the LAEBT trailing-edge dipole intensity
%[text]{"align":"center"} $\displaystyle \mu_{TE}=C_{\Gamma}d_{TE}w_{TE}.$
%[text] Conservation of circulation is represented by shedding the change of this quantity at each wake step,
%[text]{"align":"center"} $\displaystyle \Gamma_{shed}^{(k)}=-\left(\mu_{TE}^{(k)}-\mu_{TE}^{(k-1)}\right).$
        [rTE,vTE,tTE,nTE] = trailingEdgeKinematics(XWake(:,k),P);
        wTE = nTE.'*vTE;
        % Mid-plane dipole intensity mu_TE=d_TE*w_TE has the dimensions of
        % circulation. A point vortex represents the change shed during the
        % current wake interval.
        GammaTailDipole = P.wake.CGamma*dTE*wTE;
        GammaNew = -(GammaTailDipole-GammaTailDipoleOld);
        GammaTailDipoleOld = GammaTailDipole;

        releasePos = rTE+P.wake.releaseOffset*tTE;
        pos = [pos;releasePos.']; %#ok<AGROW>
        gamma = [gamma;GammaNew]; %#ok<AGROW>
        age = [age;0]; %#ok<AGROW>

        % Optional culling is for visualization/runtime only. It breaks exact
        % circulation accounting and is inactive with the default parameters.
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

%%
%[text] ## Regularized Biot--Savart interaction
%[text] A point vortex of circulation $\Gamma_j$ induces the velocity
%[text]{"align":"center"} $\displaystyle \mathbf v_{i\leftarrow j}=\frac{\Gamma_j}{2\pi}\frac{1}{r_{ij}^2}\begin{bmatrix}-\Delta z_{ij}\\ \Delta x_{ij}\end{bmatrix}.$
%[text] The singular core is regularized with
%[text]{"align":"center"} $\displaystyle g_{\sigma}(r)=1-\exp\left(-\frac{r^2}{2\sigma^2}\right),$
%[text] so that $1/r^2$ is replaced by $g_{\sigma}(r)/r^2$. Self-induction is removed by setting the diagonal of the interaction matrix to zero. The wake positions are advanced with a midpoint step.
function velocity = biotSavartVelocity(pos,gamma,sigma)
% Positive circulation is counter-clockwise. A Lamb-Oseen-type core removes
% the point-vortex singularity without changing the far-field 1/r velocity.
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

function d = crossSectionDepth(s,P)
    d = interp1(P.geom.s,P.geom.d,s,'linear','extrap');
    d = max(d,0);
end

