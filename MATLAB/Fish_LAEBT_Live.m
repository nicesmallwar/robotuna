%[text]{"align":"center"} # Bioinspired Robotics
%[text]{"align":"center"} ### prof. S. Cinquemani, ing. G. Bianchi
%[text]{"align":"center"} ### A.Y. 2026/2027
%[text]{"align":"center"} # Large-Amplitude Elongated-Body Theory (LAEBT) simulation of a swimming fish
%[text]{"align":"center"} ## Main script
%[text]{"align":"center"} This Live Script is the guided version of the LAEBT model. The companion file `Fish_LAEBT_standard.m` contains the conventional self-contained script that can be used once the model is familiar.

clear
close all
clc

laebtApplyPlotDefaults();

%%
%[text] ## Define the fish as a chain of rigid links connected by hinges
%[text] The fish swims head first approximately in the negative $x$ direction. The multibody model uses the head position and the **absolute** orientation of each link as generalized coordinates:
%[text]{"align":"center"} $\\displaystyle{ \\mathbf {q}= \\left\[  x\_H  \\; z\_H \\;  \\theta\_1 \\; \\cdots  \\; \\theta\_N \\right\]^T$
%[text] The relative rotation of joint $j$ is
%[text]{"align":"center"} $\\displaystyle \\alpha\_j=\\theta\_{j+1}-\\theta\_j.$
%[text] A prescribed joint follows the selected travelling-wave-like motion, while a passive joint remains a dynamic degree of freedom. Translation, heave and head pitch are always free.

P = laebtSetup();

%%
%[text] ## Write the multibody equation of motion using Lagrange equations
%[text] The multibody derivation is not developed in detail during the lecture. For each generalized coordinate $q\_r$ the code uses
%[text]{"align":"center"} $\\displaystyle \\frac{d}{dt}\\left(\\frac{\\partial T}{\\partial \\dot q\_r}\n\\right)-\\frac{\\partial T}{\\partial q\_r}=Q\_r.$
%[text] For a chain of rigid links, the centre-of-mass velocity of link $i$ is obtained from its Jacobian,
%[text]{"align":"center"} $\\displaystyle \\mathbf v\_{G\_i}=\\mathbf J\_i(\\mathbf q),\\dot{\\mathbf q},$
%[text] and the rigid-body mass matrix is assembled as
%[text]{"align":"center"} $\\displaystyle \\mathbf M\_b=\\sum\_{i=1}^{N}m\_i\\mathbf J\_i^T\\mathbf J\_i+\\sum\_{i=1}^{N}I\_i\\mathbf e\_{\\theta\_i}\\mathbf e\_{\\theta\_i}^{T}.$
%[text] The detailed construction of $\\mathbf M\_b$, the velocity-dependent terms and the exact prescribed-joint constraints can be inspected in `laebtRunSimulation.m`.

%%
%[text] ## Compute the hydrodynamic force using LAEBT
%[text] The tangent $\\hat{\\mathbf t}$ points from head to tail and $\\hat{\\mathbf n}$ is the corresponding normal. With the fluid at rest,
%[text]{"align":"center"} $\\displaystyle \\mathbf v\_{body}=-u\\hat{\\mathbf t}+w\\hat{\\mathbf n}.$
%[text] The added mass per unit length is approximated from the local body span $d(s)$ as
%[text]{"align":"center"} $\\displaystyle m\_a(s)= \\rho\\frac{\\pi d^2(s)}{4}.$
%[text] The reactive LAEBT force per unit length is the expression derived in the lecture:
%[text]{"align":"center"} $\\displaystyle \\mathbf f\_R=-\\frac{\\partial}{\\partial t}\\left(m\_aw\\hat{\\mathbf n} \\right)-\\frac{\\partial}{\\partial s}\\left(m\_auw\\hat{\\mathbf n}+\\frac12m\_aw^2\\hat{\\mathbf t}\\right).$
%[text] The acceleration-dependent part is assembled into an added-mass matrix $\\mathbf M\_a$, so that the numerical dynamics is solved in the form
%[text]{"align":"center"} $\\displaystyle (\\mathbf M\_b+\\mathbf M\_a)\\ddot{\\mathbf q}=\\mathbf Q\_{joint}+\\mathbf Q\_{R,0}+\\mathbf Q\_{drag}-\\mathbf c\_b.$
%%
%[text] ## Integrate numerically the equation of motion
%[text] The selected relative angles are imposed exactly only at prescribed joints. The remaining coordinates are integrated with a fourth-order Runge--Kutta scheme.
%[text]{"align":"center"} <u>**If the simulation starts from rest, the mean swimming speed changes during the transient. In this phase the kinetic-storage power**</u> $P\_k$ <u>**does not need to have zero cycle average. To inspect the periodic energetic balance, estimate the steady swimming speed and rerun the simulation using it as initial speed.**</u>

[sim,Pow] = laebtRunSimulation(P);

%%
%[text] ## Power balance
%[text] The quantities plotted by the code use the same notation adopted in the slides. Elastic power is
%[text]{"align":"center"} $\\displaystyle P\_{el}=\\mathbf Q\_{el}^{T}\\dot{\\mathbf q},$
%[text] while the kinetic energy stored in the fish body and in the reactive added-mass fluid field is
%[text]{"align":"center"} $\\displaystyle T\_k=\\frac12\\dot{\\mathbf q}^{T}(\\mathbf M\_b+\\mathbf M\_a)\\dot{\\mathbf q},\\qquad P\_k=-\\frac{dT\_k}{dt}.$
%[text] The actuator power is
%[text]{"align":"center"} $\\displaystyle P\_{mus}=\\mathbf Q\_{active}^{T}\\dot{\\mathbf q}.$
%[text] With the optional empirical drag kept separate from the LAEBT fluid power, the numerical balance is
%[text]{"align":"center"} $\\displaystyle P\_{mus}+P\_{el}+P\_k+P\_{damp}-P\_w-P\_{drag}=0.$
%[text] Figure 8 isolates $P\_{el,j}$ and $P\_{k,j}$ because passive stiffness is most useful when these two oscillatory contributions compensate each other.

%%
%[text] ## Point-vortex wake
%[text] The wake is reconstructed **after** the fish dynamics has been solved and never feeds back into the LAEBT equations. Skip it when only motion, forces and power are required.
%[text] The trailing-edge dipole intensity used by the visualization model is
%[text]{"align":"center"} $\\displaystyle \\mu\_{TE}=C\_{\\Gamma},d\_{TE}w\_{TE},$
%[text] and the circulation released during a wake time step is
%[text]{"align":"center"} $\\displaystyle \\Gamma\_{shed}^{(k)}=-\\left(\\mu\_{TE}^{(k)}-\\mu\_{TE}^{(k-1)}\\right).$
%[text] The shed vortices are convected by the regularized Biot--Savart law. For vortex $j$ acting on vortex $i$,
%[text]{"align":"center"} $\\displaystyle \\mathbf v\_{i\\leftarrow j}=\\frac{\\Gamma\_j}{2\\pi} \\,\\frac{1-e^{-r\_{ij}^2/(2\\sigma^2)}}{r\_{ij}^2}\[-\\Delta z\_{ij} \\; \\; \\Delta x\_{ij}\] .$

showWake = questdlg(['The simulation is complete. Do you want to compute ', ...
    'the point-vortex wake with Biot-Savart roll-up and show the animation?'], ...
    'LAEBT fish - wake visualization', ...
    'Compute and show wake','Skip wake','Compute and show wake');

W = [];
if strcmp(showWake,'Compute and show wake')
    W = laebtBuildPointVortexWake(sim.t,sim.X,P);
    laebtAnimateFishAndWake(W,P);
end
%%
%[text] ## Plot the results
%[text] The figures show linear and angular kinematics, hydrodynamic loads, active torque, the complete power decomposition, grouped energy terms and the joint-by-joint elastic/reactive balance. Wake diagnostics are added only when the wake has been computed.

laebtPlotSimulationResults(sim,Pow,W,P);

%%
%[text] ## How to use this code
%[text] 1. Run a simulation that starts with the fish at rest and estimate its asymptotic swimming speed.
%[text] 2. Repeat the simulation using that speed as initial condition and verify that the kinetic-storage term approaches a periodic behavior.
%[text] 3. Change the passive stiffnesses $k\_j$ and inspect $P\_{el,j}+P\_{k,j}$.
%[text] 4. Change one or more joints from prescribed to passive and compare the realized motion and muscular power.
%[text] 5. Optimize the swimming performance (thrust, power, efficiency) by changing the passive stiffnesses, and the kinematic parameters of the wave motion.
%[text] 6. Compute the wake only when the dynamical solution is satisfactory. \

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
