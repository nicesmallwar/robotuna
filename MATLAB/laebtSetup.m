%[text] # LAEBT model setup
%[text] This function collects all model parameters and opens the two input dialogs used by the student interface. The numerical defaults are grouped here so that the simulation functions contain no hidden tuning parameters.
function P = laebtSetup()
%LAEBTSETUP Collect default parameters and open the student input dialogs.
P = defaultParameters();
P = interactiveSetup(P);
validateParameters(P);
end

%%
%[text] ## Default geometry, hydrodynamics and gait
%[text] The fish is represented by rigid links with length $l_i$, mass $m_i$ and planar moment of inertia
%[text]{"align":"center"} $\displaystyle I_i=\frac{m_i l_i^2}{12}.$
%[text] The span distribution $d(s)$ is prescribed through a normalized body profile and scaled by the maximum span entered by the user. The corresponding LAEBT added mass per unit length is later evaluated as
%[text]{"align":"center"} $\displaystyle m_a(s)=\rho\frac{\pi d^2(s)}{4}.$
function P = defaultParameters()
% All defaults are collected here so the main script contains no hidden gains
% or scattered parameters. Students normally do not need to edit this block.
    P.n_link = 3;
    P.l_vec = [0.19,0.10,0.10];
    P.m_vec = [0.70,0.05,0.05];
    P.J_vec = P.m_vec.*P.l_vec.^2/12;

    % Fixed normalized body profile. Students specify only its maximum span.
    P.geom.sNorm = [0,0.025,0.12,0.19,0.29,0.39]/0.39;
    P.geom.dRel = [0,0.080,0.10,0.070,0.030,0.090]/0.10;
    P.geom.dMax = 0.10;
    P.geom.s = P.geom.sNorm*sum(P.l_vec);
    P.geom.d = P.geom.dRel*P.geom.dMax;

    P.hydro.rho = 1000;
    P.hydro.nGauss = 5;
    % Optional empirical drag correction. CdAxial is exposed in the GUI;
    % CdAxial = 0 gives the pure reactive LAEBT model used in the lecture.
    % The normal resistive correction Cn is left at zero in the student version.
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

%%
%[text] ## Student input dialogs
%[text] The first dialog defines the body and the simulation. The second defines the joint type and gait. A flag equal to 1 imposes the selected relative kinematics, whereas a flag equal to 0 leaves the joint passive and dynamically free.
%[text] For a prescribed joint $j$, the reference motion is
%[text]{"align":"center"} $\displaystyle \alpha_j(t)=A_j\,r(t)\sin(2\pi f t+\phi_j),$
%[text] where $r(t)$ is a smooth start-up ramp. Passive joints ignore the prescribed amplitude and evolve under inertia, hydrodynamics, stiffness and damping.
function P = interactiveSetup(P)
% Student interface. Each relative joint is either prescribed (1) or
% passive/free (0). There is no tracking controller and therefore no PID
% tuning. Global translation, heave and pitch remain dynamically free.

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

%%
%[text] ## Check the selected parameters
%[text] Before starting the simulation, dimensions and physical ranges are checked to avoid inconsistent vectors or non-positive geometric and temporal parameters.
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
% Only used to propose convenient GUI defaults when the student changes the
% number of links. Explicit student inputs are never interpolated.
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

