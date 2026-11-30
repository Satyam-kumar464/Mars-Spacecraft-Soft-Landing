clc;
clear;
close all;

%% MARS SPACECRAFT SOFT LANDING

runAnimation          = true;
animationStride       = 40;
runSimulinkComparison = true;

%% 1. MARS PLANETARY PROPERTIES

mars.G = 6.67430e-11;
mars.mass = 6.4171e23;
mars.radius = 3.3895e6;

mars.mu = mars.G*mars.mass;
mars.g0 = mars.mu/mars.radius^2;

%% 2. SPACECRAFT PROPERTIES

spacecraft.m0 = 500;
spacecraft.frontalArea = 15.96;
spacecraft.Cd = 1.5;

spacecraft.h0 = 80000;
spacecraft.v0 = 1500;

%% 3. MARS ATMOSPHERIC REFERENCE DATA

atmosphere.altitude = [ ...
    -8000 -7000 -6115.1 -6105.1 -6000 ...
    -5000 -4000 -3000 -2000 -1000 ...
     0 1000 2000 3000 4000 5000 6000 7000 ...
     8000 9000 10000 15000 20000 25000 ...
     30000 40000 50000 60000 70000 80000];

atmosphere.temperature = [ ...
    214 214 214 214 214 ...
    214 214 214 214 214 ...
    214 213.9 213.8 213.6 213.4 212.9 212.4 210.8 ...
    209.2 207.1 205.0 196.2 188.3 181.2 ...
    175.0 162.4 152.2 144.2 139.5 139.0];

atmosphere.pressure = 100*[ ...
    13.1 12.0 11.0 11.0 10.9 ...
    10.0 9.16 8.36 7.63 6.96 ...
    6.36 5.80 5.30 4.84 4.41 4.03 3.68 3.35 ...
    3.06 2.79 2.54 1.56 0.947 0.562 ...
    0.328 0.106 0.0315 0.00878 0.00233 0.000608];

atmosphere.density = [ ...
    3.21e-2 2.94e-2 2.71e-2 2.71e-2 2.68e-2 ...
    2.45e-2 2.24e-2 2.04e-2 1.87e-2 1.70e-2 ...
    1.55e-2 1.42e-2 1.30e-2 1.18e-2 1.08e-2 ...
    9.90e-3 9.06e-3 8.32e-3 7.65e-3 7.04e-3 ...
    6.47e-3 4.17e-3 2.63e-3 1.62e-3 ...
    9.80e-4 3.40e-4 1.08e-4 3.18e-5 ...
    8.73e-6 2.29e-6];

%% 4. ATMOSPHERIC PROPERTIES AND PLOTS

mars.h_min = 0;
mars.h_max = 80000;

h_plot = linspace(mars.h_min,mars.h_max,500);
[T_plot,P_plot,rho_plot] = marsAtmosphere(h_plot,atmosphere);

% Density table with 1 m altitude spacing
atmosphere.altitudeFine = (-100:1:80000)';
[~,~,atmosphere.densityFine] = ...
    marsAtmosphere(atmosphere.altitudeFine,atmosphere);

figure;
semilogy(h_plot/1000,rho_plot,'LineWidth',2);
xlabel('Altitude (km)');
ylabel('Density (kg/m^3)');
title('Mars Atmospheric Density Profile');
grid on;

figure;
subplot(2,1,1);
plot(h_plot/1000,T_plot,'LineWidth',2);
xlabel('Altitude (km)');
ylabel('Temperature (K)');
title('Mars Atmospheric Temperature');
grid on;

subplot(2,1,2);
semilogy(h_plot/1000,P_plot,'LineWidth',2);
xlabel('Altitude (km)');
ylabel('Pressure (Pa)');
title('Mars Atmospheric Pressure');
grid on;

%% 5. INITIAL CONDITIONS

if spacecraft.h0 < min(atmosphere.altitude) || ...
        spacecraft.h0 > max(atmosphere.altitude)
    error('Initial altitude is outside the atmospheric data range.');
end

if spacecraft.v0 <= 0
    error('Initial downward velocity must be positive.');
end

[T_initial,P_initial,rho_initial] = ...
    marsAtmosphere(spacecraft.h0,atmosphere);

g_initial = marsGravity(spacecraft.h0,mars);

D_initial = 0.5*rho_initial*spacecraft.Cd* ...
    spacecraft.frontalArea*spacecraft.v0^2;

fprintf('\n========== INITIAL CONDITIONS ==========\n');
fprintf('Mars surface gravity       : %.4f m/s^2\n',mars.g0);
fprintf('Initial spacecraft mass    : %.2f kg\n',spacecraft.m0);
fprintf('Initial altitude           : %.2f km\n',spacecraft.h0/1000);
fprintf('Initial downward velocity  : %.2f m/s\n',spacecraft.v0);
fprintf('Initial atmospheric density: %.6e kg/m^3\n',rho_initial);
fprintf('Initial gravity            : %.4f m/s^2\n',g_initial);
fprintf('Initial aerodynamic drag   : %.4f N\n',D_initial);

%% PHASE 1: DESCENT BEFORE PARACHUTE DEPLOYMENT

parachute.h_deploy = 11200;

odeOptions = odeset('RelTol',1e-8,'AbsTol',1e-10);

[h_phase1,Y_phase1] = ode45( ...
    @(h,y) velocityODEBody(h,y,mars,spacecraft,atmosphere), ...
    [spacecraft.h0 parachute.h_deploy], ...
    [spacecraft.v0; 0],odeOptions);

v_phase1    = Y_phase1(:,1);
time_phase1 = Y_phase1(:,2);

v_deploy = v_phase1(end);

fprintf('\n========== PHASE 1 RESULTS ==========\n');
fprintf('Parachute deployment altitude: %.2f km\n',parachute.h_deploy/1000);
fprintf('Velocity at deployment       : %.3f m/s\n',v_deploy);
fprintf('Time at deployment           : %.3f s\n',time_phase1(end));

%% PHASE 2: PARACHUTE DESCENT

parachute.diameter = 21.5;
parachute.area = pi*parachute.diameter^2/4;

parachute.h_separation = 2100;
parachute.v_target = 89;

parachute.Cd_effective = fzero( ...
    @(Cd) parachuteVelocityAtSeparation( ...
    Cd,parachute.h_deploy,parachute.h_separation,v_deploy, ...
    mars,spacecraft,atmosphere,parachute) - parachute.v_target, ...
    [0.001 0.3]);

[h_phase2,Y_phase2] = ode45( ...
    @(h,y) velocityODEParachute( ...
    h,y,mars,spacecraft,atmosphere,parachute), ...
    [parachute.h_deploy parachute.h_separation], ...
    [v_deploy; time_phase1(end)],odeOptions);

v_phase2    = Y_phase2(:,1);
time_phase2 = Y_phase2(:,2);

v_separation = v_phase2(end);

fprintf('\n========== PHASE 2 RESULTS ==========\n');
fprintf('Parachute diameter           : %.2f m\n',parachute.diameter);
fprintf('Geometric canopy area        : %.2f m^2\n',parachute.area);
fprintf('Effective parachute Cd       : %.15f (calibrated)\n',parachute.Cd_effective);
fprintf('Parachute deployment altitude: %.2f km\n',parachute.h_deploy/1000);
fprintf('Velocity at deployment       : %.3f m/s\n',v_deploy);
fprintf('Separation altitude          : %.2f km\n',parachute.h_separation/1000);
fprintf('Velocity at separation       : %.3f m/s\n',v_separation);
fprintf('Time at separation           : %.3f s\n',time_phase2(end));

Cd_in_simulink = 0.048290625209966;
if abs(parachute.Cd_effective-Cd_in_simulink)/Cd_in_simulink > 1e-6
    warning(['Calibrated parachute Cd differs from the number typed in ' ...
        'the Simulink block "MATLAB Function" (Parachute_Drag). ' ...
        'Update that number to %.15f'],parachute.Cd_effective);
end

%% PHASE 3: SEPARATION AND POWERED DESCENT

%% 6. MASS BREAKDOWN

stage3.massBeforeSeparation = spacecraft.m0;
stage3.separatedMass = 100;

stage3.initialMass = ...
    stage3.massBeforeSeparation-stage3.separatedMass;

stage3.propellantMass = 100;
stage3.dryMass = stage3.initialMass-stage3.propellantMass;

if stage3.initialMass <= 0 || stage3.dryMass <= 0
    error('Invalid Stage 3 mass breakdown. Check separated and propellant masses.');
end

%% 7. THRUSTER PROPERTIES

stage3.numberOfEngines = 8;
stage3.maxThrustPerEngine = 3100;
stage3.maxThrust = stage3.numberOfEngines* ...
    stage3.maxThrustPerEngine;

stage3.Isp = 225;
stage3.standardGravity = 9.80665;

%% 8. POWERED DESCENT AERODYNAMIC PROPERTIES

stage3.frontalArea = 4.0;
stage3.Cd = 1.5;

%% 9. INITIAL CONDITIONS AND LANDING TARGET

h = parachute.h_separation;
v = v_separation;
m = stage3.initialMass;

stage3.touchdownAltitude = 0;
stage3.touchdownVelocity = 0;

% Reference velocity for constant deceleration
stage3.a_ref = (parachute.v_target^2 - stage3.touchdownVelocity^2) / ...
    (2*parachute.h_separation);

stage3.hEps = 1e-3;

%% 10. PID CONTROLLER

pid.Kp = 0.1;
pid.Ki = 0.005;
pid.Kd = 0.02;
pid.N  = 100;

%% 11. SIMULATION SETTINGS

maxSimulationTime = 300;

% State vector: [altitude; velocity; mass; PID integral; PID filter state]
y0 = [h; v; m; 0; 0];

%% 12. POWERED DESCENT SIMULATION

stage3Options = odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.01, ...
    'Events',@(t,y) phase3Events(t,y,stage3));

[t3,y3,te3,ye3,ie3] = ode45( ...
    @(t,y) phase3ODE(t,y,mars,stage3,atmosphere,pid), ...
    [0 maxSimulationTime],y0,stage3Options);

if ~isempty(te3) && t3(end) < te3(end)
    t3(end+1,1)  = te3(end);
    y3(end+1,:)  = ye3(end,:);
end

h3 = y3(:,1);
v3 = y3(:,2);
m3 = y3(:,3);

% Calculate thrust, drag and reference velocity
nSamples = numel(t3);
T3 = zeros(nSamples,1);
D3 = zeros(nSamples,1);
g3 = zeros(nSamples,1);
v_reference3 = zeros(nSamples,1);
control_acceleration3 = zeros(nSamples,1);
required_deceleration3 = zeros(nSamples,1);

for k = 1:nSamples
    c = phase3Controller(y3(k,:)',mars,stage3,atmosphere,pid);
    T3(k) = c.T;
    D3(k) = c.D;
    g3(k) = c.g;
    v_reference3(k) = c.v_ref;
    control_acceleration3(k) = c.u_pid;
    required_deceleration3(k) = c.a_req;
end

%% 13. RESULTS AND VALIDATION

fprintf('\n========== PHASE 3: POWERED DESCENT ==========\n');

fprintf('Altitude at separation       : %.2f m\n',h3(1));
fprintf('Velocity at separation       : %.3f m/s\n',v3(1));

fprintf('Mass before separation       : %.2f kg\n',stage3.massBeforeSeparation);
fprintf('Mass removed at separation   : %.2f kg\n',stage3.separatedMass);
fprintf('Mass after separation        : %.2f kg\n',stage3.initialMass);
fprintf('Initial propellant mass      : %.2f kg\n',stage3.propellantMass);
fprintf('Dry mass                     : %.2f kg\n',stage3.dryMass);

fprintf('Final altitude               : %.6f m\n',h3(end));
fprintf('Touchdown velocity           : %.4f m/s\n',v3(end));
fprintf('Final mass                   : %.2f kg\n',m3(end));
fprintf('Propellant consumed          : %.2f kg\n',m3(1)-m3(end));
fprintf('Maximum thrust commanded     : %.2f N\n',max(T3));
fprintf('Maximum body drag in Phase 3 : %.2f N\n',max(D3));
fprintf('Powered descent duration     : %.2f s\n',t3(end));

if h3(end) <= stage3.touchdownAltitude + 1e-6

    fprintf('\nTOUCHDOWN EVENT DETECTED.\n');

    if v3(end) <= 1.0
        fprintf('Touchdown speed is below 1 m/s.\n');
    else
        fprintf('WARNING: Touchdown speed exceeds 1 m/s.\n');
    end

elseif m3(end) <= stage3.dryMass + 1e-9

    warning('Propellant exhausted before touchdown.');

else

    warning('Maximum simulation time reached before touchdown.');

end

%% 14. COMPLETE DESCENT

t_all = [time_phase1;
         time_phase2(2:end);
         time_phase2(end) + t3(2:end)];

h_total = [h_phase1; h_phase2(2:end); h3(2:end)];
v_total = [v_phase1; v_phase2(2:end); v3(2:end)];

fprintf('\nTotal descent time (entry -> touchdown): %.3f s\n',t_all(end));

figure;
plot(h_total/1000,v_total,'LineWidth',2);
set(gca,'XDir','reverse');
xline(11.2,'--r','Parachute deployment');
xline(2.1,'--k','Parachute/backshell separation');
xlabel('Altitude (km)');
ylabel('Downward velocity (m/s)');
title('Mars Spacecraft Velocity: All Three Phases');
legend('Velocity','Parachute deployment','Parachute separation', ...
    'Location','best');
grid on;

%% 15. PHASE 3 GRAPHS

figure;
plot(t3,h3,'LineWidth',2);
xlabel('Time (s)');
ylabel('Altitude (m)');
title('Phase 3: Powered Descent Altitude');
grid on;

figure;
plot(t3,v3,'LineWidth',2);
hold on;
plot(t3,v_reference3,'--','LineWidth',1.5);
xlabel('Time (s)');
ylabel('Downward velocity (m/s)');
title('Phase 3: Velocity Control');
legend('Actual velocity','Desired velocity','Location','best');
grid on;

figure;
plot(h3,v3,'LineWidth',2);
hold on;
plot(h3,v_reference3,'--','LineWidth',1.5);
set(gca,'XDir','reverse');
xlabel('Altitude (m)');
ylabel('Downward velocity (m/s)');
title('Phase 3: Velocity vs Altitude (landing at h = 0)');
legend('Actual velocity','Reference profile','Location','best');
grid on;

figure;
plot(t3,T3/1000,'LineWidth',2);
xlabel('Time (s)');
ylabel('Total thrust (kN)');
title('Phase 3: Thruster Command');
grid on;

figure;
plot(t3,m3,'LineWidth',2);
xlabel('Time (s)');
ylabel('Spacecraft mass (kg)');
title('Phase 3: Mass Reduction Due to Propellant Consumption');
grid on;

figure;
plot(t3,D3,'LineWidth',2);
xlabel('Time (s)');
ylabel('Body aerodynamic drag (N)');
title('Phase 3: Atmospheric Drag');
grid on;

%% 16. COMPLETE VELOCITY PROFILE

figure;
plot(t_all,v_total,'LineWidth',2);

hold on;
xline(time_phase1(end),'--r','Parachute Deployment');
xline(time_phase2(end),'--k','Parachute Separation');

xlabel('Time (s)');
ylabel('Downward Velocity (m/s)');
title('Complete Spacecraft Velocity vs Time');

legend('Velocity','Parachute Deployment', ...
    'Parachute Separation','Location','best');

grid on;

%% 17. MATLAB AND SIMULINK COMPARISON

matlabResult.t_all = t_all;
matlabResult.h_all = h_total;
matlabResult.v_all = v_total;
matlabResult.t_end = t_all(end);
matlabResult.h_end = h3(end);
matlabResult.v_end = v3(end);
matlabResult.m_end = m3(end);
matlabResult.T_max = max(T3);

if runSimulinkComparison
    compareWithSimulink('simulink_calc',matlabResult);
end

%% 18. MARS LANDING ANIMATION WITH LIVE GRAPHS

if runAnimation

    % Playback speed = simulated seconds per real second
    % [entry  parachute  powered]  (larger = faster)
    playSpeed = [6 6 2];

    % Set true to save the animation as mars_landing.mp4
    saveVideo = false;

    % Thrust and mass for the complete descent
    nPre  = numel(time_phase1) + numel(time_phase2) - 1;
    T_all = [zeros(nPre,1); T3(2:end)];
    m_all = [spacecraft.m0*ones(nPre,1); m3(2:end)];

    animateMarsLanding( ...
        t_all, h_total, v_total, T_all, m_all, ...
        time_phase1(end), time_phase2(end), ...
        parachute.h_deploy, parachute.h_separation, ...
        playSpeed, saveVideo);

end
%% LOCAL FUNCTIONS

function g = marsGravity(h,mars)

    g = mars.mu./(mars.radius+h).^2;

end

function [T,P,rho] = marsAtmosphere(h,atmosphere)

    if any(h(:) < min(atmosphere.altitude)) || ...
       any(h(:) > max(atmosphere.altitude))
        error('Altitude outside atmospheric reference data range.');
    end

    T = interp1(atmosphere.altitude, ...
        atmosphere.temperature,h,'pchip');

    P = exp(interp1(atmosphere.altitude, ...
        log(atmosphere.pressure),h,'pchip'));

    rho = exp(interp1(atmosphere.altitude, ...
        log(atmosphere.density),h,'pchip'));

end

function dy = velocityODEBody(h,y,mars,spacecraft,atmosphere)

    v = y(1);

    if v <= 0
        error('Velocity reached zero or became negative in Phase 1.');
    end

    [~,~,rho] = marsAtmosphere(h,atmosphere);
    g = marsGravity(h,mars);

    D_body = 0.5*rho*spacecraft.Cd* ...
        spacecraft.frontalArea*v^2;

    dv_dh = (D_body/spacecraft.m0-g)/v;
    dt_dh = -1/v;

    dy = [dv_dh; dt_dh];

end

function dy = velocityODEParachute( ...
    h,y,mars,spacecraft,atmosphere,parachute)

    v = y(1);

    if v <= 0
        error('Velocity reached zero or became negative in Phase 2.');
    end

    [~,~,rho] = marsAtmosphere(h,atmosphere);
    g = marsGravity(h,mars);

    D_body = 0.5*rho*spacecraft.Cd* ...
        spacecraft.frontalArea*v^2;

    D_parachute = 0.5*rho*parachute.Cd_effective* ...
        parachute.area*v^2;

    D_total = D_body+D_parachute;

    dv_dh = (D_total/spacecraft.m0-g)/v;
    dt_dh = -1/v;

    dy = [dv_dh; dt_dh];

end

function v_end = parachuteVelocityAtSeparation( ...
    Cd,h_deploy,h_separation,v_deploy, ...
    mars,spacecraft,atmosphere,parachute)

    parachute.Cd_effective = Cd;

    options = odeset('RelTol',1e-8,'AbsTol',1e-10);

    [~,Y] = ode45( ...
        @(h,y) velocityODEParachute( ...
        h,y,mars,spacecraft,atmosphere,parachute), ...
        [h_deploy h_separation],[v_deploy; 0],options);

    v_end = Y(end,1);

end

function c = phase3Controller(y,mars,stage3,atmosphere,pid)

    h  = y(1);
    v  = y(2);
    m  = y(3);
    xi = y(4);
    xf = y(5);

    g = marsGravity(h,mars);

    [~,~,rho] = marsAtmosphere(h,atmosphere);

    D_body = 0.5*rho*stage3.Cd*stage3.frontalArea*v^2;

    vtd = stage3.touchdownVelocity;

    v_ref = sqrt(vtd^2 + 2*stage3.a_ref*max(h,0));

    e = v - v_ref;
    u_pid = pid.Kp*e + pid.Ki*xi + pid.Kd*pid.N*(e - xf);

    a_req = (v^2 - vtd^2)/(2*max(h,stage3.hEps));

    if m > stage3.dryMass
        T_raw = m*g - D_body + m*(u_pid + a_req);
    else
        T_raw = 0;
    end

    c.T     = min(max(T_raw,0),stage3.maxThrust);
    c.D     = D_body;
    c.g     = g;
    c.v_ref = v_ref;
    c.e     = e;
    c.u_pid = u_pid;
    c.a_req = a_req;

end

function dy = phase3ODE(~,y,mars,stage3,atmosphere,pid)

    v = y(2);
    m = y(3);
    xf = y(5);

    c = phase3Controller(y,mars,stage3,atmosphere,pid);

    acceleration = c.g - c.D/m - c.T/m;

    if v <= 0 && acceleration < 0
        acceleration = 0;
    end

    dh = -v;
    dm = -c.T/(stage3.Isp*stage3.standardGravity);
    dIntegral = c.e;
    dFilter = pid.N*(c.e - xf);

    dy = [dh; acceleration; dm; dIntegral; dFilter];

end

function [value,isterminal,direction] = phase3Events(~,y,stage3)

    value      = [y(1) - stage3.touchdownAltitude; ...
                  y(3) - stage3.dryMass];
    isterminal = [1; 1];
    direction  = [-1; -1];

end

function compareWithSimulink(modelName,ml)

    if ~exist([modelName '.slx'],'file')
        fprintf(['\n[Simulink comparison skipped: %s.slx not found on the ' ...
            'MATLAB path]\n'],modelName);
        return;
    end

    try
        assignin('base','mars',evalin('base','mars'));

        load_system(modelName);

        set_param(modelName,'SolverType','Variable-step', ...
            'Solver','ode45','RelTol','1e-8','AbsTol','1e-10', ...
            'MaxStep','0.01','StopTime','300');

        logSignal([modelName '/Integrator'],  1,'v_sim');
        logSignal([modelName '/Integrator1'], 1,'h_sim');
        logSignal([modelName '/MATLAB Function7'],1,'T_sim');
        logSignal([modelName '/MATLAB Function1'],1,'m_sim');

        set_param(modelName,'SignalLogging','on', ...
            'SignalLoggingName','logsout','ReturnWorkspaceOutputs','on');

        simOut = sim(modelName);
        logs = simOut.logsout;

        t_s = logs.getElement('v_sim').Values.Time;
        v_s = logs.getElement('v_sim').Values.Data;
        h_s = logs.getElement('h_sim').Values.Data;
        T_s = logs.getElement('T_sim').Values.Data;
        m_s = logs.getElement('m_sim').Values.Data;

        hGrid = [linspace(79000,2200,200) linspace(2100,5,300) ...
                 5:-0.5:0.5];
        [hm,im] = unique(ml.h_all,'last');
        vM = interp1(hm,ml.v_all(im),hGrid);
        [hs,is] = unique(h_s,'last');
        vS = interp1(hs,v_s(is),hGrid);

        fprintf('\n========== MATLAB vs SIMULINK ==========\n');
        fprintf('                         MATLAB        Simulink\n');
        fprintf('Total time (s)       : %10.4f    %10.4f\n',ml.t_end,t_s(end));
        fprintf('Final altitude (m)   : %10.5f    %10.5f\n',ml.h_end,h_s(end));
        fprintf('Touchdown speed (m/s): %10.5f    %10.5f\n',ml.v_end,v_s(end));
        fprintf('Final mass (kg)      : %10.4f    %10.4f\n',ml.m_end,m_s(end));
        fprintf('Max thrust (N)       : %10.2f    %10.2f\n',ml.T_max,max(T_s));
        fprintf('Max |v_MATLAB - v_Simulink| over altitude : %.5f m/s\n', ...
            max(abs(vM-vS)));

        figure;
        subplot(2,1,1);
        plot(ml.h_all/1000,ml.v_all,'LineWidth',2); hold on;
        plot(h_s/1000,v_s,'--','LineWidth',1.5);
        set(gca,'XDir','reverse');
        xlabel('Altitude (km)'); ylabel('Velocity (m/s)');
        legend('MATLAB','Simulink','Location','best');
        title('MATLAB vs Simulink: velocity'); grid on;

        subplot(2,1,2);
        plot(hGrid,vM-vS,'LineWidth',1.5);
        set(gca,'XDir','reverse');
        xlabel('Altitude (m)'); ylabel('v_{MATLAB} - v_{Simulink} (m/s)');
        title('Difference'); grid on;

    catch ME
        fprintf('\n[Simulink comparison failed: %s]\n',ME.message);
    end

end

function logSignal(blockPath,portIndex,signalName)

    ph = get_param(blockPath,'PortHandles');
    set_param(ph.Outport(portIndex),'DataLogging','on', ...
        'DataLoggingNameMode','Custom','DataLoggingName',signalName);

end

function animateMarsLanding(t,h,v,T,m,tDeploy,tSep,hDeploy,hSep, ...
    playSpeed,saveVideo)

    fps = 30;

    % ---- clean data and build the playback time grid -----------------
    [t,iu] = unique(t(:));
    h = h(iu);  v = v(iu);  T = T(iu);  m = m(iu);
    tEnd = t(end);

    tGrid = 0;
    tc = 0;
    while tc < tEnd
        if tc < tDeploy
            sp = playSpeed(1);
        elseif tc < tSep
            sp = playSpeed(2);
        else
            sp = playSpeed(3);
        end
        tc = tc + sp/fps;
        tGrid(end+1) = min(tc,tEnd); %#ok<AGROW>
    end

    hg = interp1(t,h,tGrid);
    vg = interp1(t,v,tGrid);
    Tg = interp1(t,T,tGrid);
    mg = interp1(t,m,tGrid);

    maxT = max(T);
    mSep = m(find(t > tSep,1));      % mass just after separation

    % Visual altitude map (compresses the upper atmosphere)
    yMap = @(hh) interp1([0 2100 11200 80000],[0 9 18 28], ...
                         min(max(hh,0),80000));

    % ---- figure and layout ------------------------------------------
    bg  = [0.05 0.05 0.08];
    fig = figure('Name','Mars Landing Animation','Color',bg, ...
        'Position',[60 60 1250 720]);

    tl = tiledlayout(fig,3,3,'TileSpacing','compact','Padding','compact');
    title(tl,'MARS SPACECRAFT SOFT LANDING', ...
        'Color','w','FontWeight','bold');

    % ---- scene (left column) ----------------------------------------
    axS = nexttile(tl,[3 1]);
    hold(axS,'on');
    set(axS,'Color','k','XColor','none','YColor','none');
    xlim(axS,[-8 8]);
    ylim(axS,[-2 31]);

    sx = 16*rand(1,80) - 8;
    sy = 12 + 19*rand(1,80);
    plot(axS,sx,sy,'.','Color',[0.8 0.8 0.8],'MarkerSize',4);

    patch(axS,[-8 8 8 -8],[0 0 9 9],[0.55 0.25 0.12], ...
        'FaceAlpha',0.45,'EdgeColor','none');
    patch(axS,[-8 8 8 -8],[9 9 18 18],[0.45 0.2 0.1], ...
        'FaceAlpha',0.20,'EdgeColor','none');
    patch(axS,[-8 8 8 -8],[0 0 -2 -2],[0.45 0.2 0.1],'EdgeColor','none');
    plot(axS,[-8 8],[0 0],'Color',[0.9 0.5 0.2],'LineWidth',2);

    refH   = [2100 11200 80000];
    refTxt = {'2.1 km  separation','11.2 km  parachute','80 km  entry'};
    for r = 1:3
        yr = yMap(refH(r));
        plot(axS,[-8 8],[yr yr],':','Color',[0.6 0.6 0.6]);
        text(axS,-7.8,yr+0.5,refTxt{r},'Color',[0.75 0.75 0.75], ...
            'FontSize',8);
    end

    % Lander shape (relative to the foot of the legs)
    bodyX = [-0.8 0.8 0.8 -0.8];   bodyY = [0.6 0.6 2.0 2.0];
    coneX = [-0.8 0 0.8];          coneY = [2.0 3.0 2.0];
    legX  = [-0.8 -1.4 NaN 0.8 1.4];
    legY  = [ 0.6  0   NaN 0.6 0 ];

    th = linspace(0,pi,30);
    cx = 3*cos(th);
    cy = 1.5*sin(th);

    hGlow   = patch(axS,NaN,NaN,[1 0.4 0.1],'FaceAlpha',0.6, ...
        'EdgeColor','none');
    hFlame  = patch(axS,NaN,NaN,[1 0.55 0.1], ...
        'EdgeColor',[1 0.9 0.3],'LineWidth',1.5);
    hCanopy = patch(axS,NaN,NaN,[0.9 0.25 0.2],'EdgeColor','w');
    hLines  = plot(axS,NaN,NaN,'w','LineWidth',1);
    hBody   = patch(axS,bodyX,bodyY,[0.75 0.75 0.8],'EdgeColor','w');
    hCone   = patch(axS,coneX,coneY,[0.9 0.9 0.95],'EdgeColor','w');
    hLegs   = plot(axS,legX,legY,'w','LineWidth',2);

    % ---- live graphs ------------------------------------------------
    cRed  = [1 0.4 0.4];
    cBlue = [0.4 0.8 1];

    [ax1,ln1,mk1] = livePlot(tl,tGrid,hg/1000,[0.3 0.8 1], ...
        'Altitude vs time','Time (s)','Altitude (km)');
    xline(ax1,tDeploy,'--','Color',cRed);
    xline(ax1,tSep,'--','Color',cBlue);

    [ax2,ln2,mk2] = livePlot(tl,tGrid,vg,[1 0.8 0.2], ...
        'Velocity vs time','Time (s)','Downward velocity (m/s)');
    xline(ax2,tDeploy,'--','Color',cRed);
    xline(ax2,tSep,'--','Color',cBlue);

    [ax3,ln3,mk3] = livePlot(tl,hg/1000,vg,[0.5 1 0.5], ...
        'Velocity vs altitude','Altitude (km)','Downward velocity (m/s)');
    set(ax3,'XDir','reverse');
    xline(ax3,hDeploy/1000,'--','Color',cRed);
    xline(ax3,hSep/1000,'--','Color',cBlue);

    [ax4,ln4,mk4] = livePlot(tl,tGrid,Tg/1000,[1 0.5 0.2], ...
        'Thrust vs time','Time (s)','Thrust (kN)');
    xline(ax4,tSep,'--','Color',cBlue);

    [ax5,ln5,mk5] = livePlot(tl,tGrid,mg,[0.9 0.5 1], ...
        'Mass vs time','Time (s)','Mass (kg)');
    xline(ax5,tSep,'--','Color',cBlue);

    % Telemetry panel
    axT = nexttile(tl);
    set(axT,'Color',bg);
    axis(axT,'off');
    txt = text(axT,0,1,'','Units','normalized', ...
        'VerticalAlignment','top','Color','w', ...
        'FontName','Courier New','FontSize',11,'Interpreter','none');

    % ---- optional video ---------------------------------------------
    if saveVideo
        vw = VideoWriter('mars_landing.mp4','MPEG-4');
        vw.FrameRate = fps;
        open(vw);
    end

    % ---- animation loop ---------------------------------------------
    for k = 1:numel(tGrid)

        if ~ishandle(fig)
            return;     % window closed by the user
        end

        tn = tGrid(k);
        hh = hg(k);
        vv = vg(k);
        TT = Tg(k);
        mm = mg(k);

        y = yMap(hh);

        % lander
        set(hBody,'XData',bodyX,'YData',bodyY + y);
        set(hCone,'XData',coneX,'YData',coneY + y);
        set(hLegs,'XData',legX,'YData',legY + y);

        % defaults for the phase-dependent objects
        set(hCanopy,'XData',NaN,'YData',NaN);
        set(hLines,'XData',NaN,'YData',NaN);
        set(hFlame,'XData',NaN,'YData',NaN);
        set(hGlow,'XData',NaN,'YData',NaN);

        if hh > hDeploy
            phaseName = 'PHASE 1: ATMOSPHERIC ENTRY';

            % illustrative entry glow (visual effect only)
            if hh < 65000 && hh > 15000
                len = 3*sin(pi*(hh-15000)/50000);
                set(hGlow,'XData',[-0.9 0 0.9], ...
                          'YData',[y+0.6 y+0.6-len y+0.6]);
            end

        elseif hh > hSep
            phaseName = 'PHASE 2: PARACHUTE DESCENT';

            s  = min(1,(tn - tDeploy)/2);     % canopy inflates over 2 s
            cb = y + 8;
            set(hCanopy,'XData',s*cx,'YData',cb + s*cy);
            set(hLines, ...
                'XData',[-3*s -0.8 NaN 0 0 NaN 3*s 0.8], ...
                'YData',[cb y+2.0 NaN cb y+3.0 NaN cb y+2.0]);

        else
            phaseName = 'PHASE 3: POWERED DESCENT';

            % separated canopy drifts away
            dts = tn - tSep;
            cb  = yMap(hSep) + 8 + 2.5*dts;
            if cb < 33
                set(hCanopy,'XData',cx + 0.8*dts,'YData',cb + cy);
            end

            % thruster flame
            if TT > 0
                len  = 0.6 + 2.6*TT/maxT;
                yTip = max(y + 0.6 - len,0);
                set(hFlame,'XData',[-0.55 0 0.55], ...
                           'YData',[y+0.6 yTip y+0.6]);
            end
        end

        % live graphs
        set(ln1,'XData',tGrid(1:k),'YData',hg(1:k)/1000);
        set(mk1,'XData',tn,'YData',hh/1000);

        set(ln2,'XData',tGrid(1:k),'YData',vg(1:k));
        set(mk2,'XData',tn,'YData',vv);

        set(ln3,'XData',hg(1:k)/1000,'YData',vg(1:k));
        set(mk3,'XData',hh/1000,'YData',vv);

        set(ln4,'XData',tGrid(1:k),'YData',Tg(1:k)/1000);
        set(mk4,'XData',tn,'YData',TT/1000);

        set(ln5,'XData',tGrid(1:k),'YData',mg(1:k));
        set(mk5,'XData',tn,'YData',mm);

        % telemetry
        if hh <= hSep
            propUsed = max(0,mSep - mm);
        else
            propUsed = 0;
        end

        set(txt,'String',sprintf([ ...
            '%s\n\n' ...
            'Time          : %7.2f s\n' ...
            'Altitude      : %7.3f km\n' ...
            'Velocity      : %7.2f m/s\n' ...
            'Thrust        : %7.1f N\n' ...
            'Mass          : %7.2f kg\n' ...
            'Propellant    : %7.2f kg used'], ...
            phaseName,tn,hh/1000,vv,TT,mm,propUsed));

        drawnow;

        if saveVideo
            writeVideo(vw,getframe(fig));
        end
    end

    % ---- touchdown message ------------------------------------------
    set(hFlame,'XData',NaN,'YData',NaN);
    text(axS,0,6,'TOUCHDOWN','Color',[0.3 1 0.3],'FontSize',16, ...
        'FontWeight','bold','HorizontalAlignment','center');
    text(axS,0,4.5,sprintf('%.3f m/s',vg(end)),'Color',[0.3 1 0.3], ...
        'FontSize',12,'HorizontalAlignment','center');
    drawnow;

    if saveVideo
        for rep = 1:fps
            writeVideo(vw,getframe(fig));
        end
        close(vw);
        fprintf('Animation saved to mars_landing.mp4\n');
    end

end

function [ax,ln,mk] = livePlot(tl,xFull,yFull,col,ttl,xl,yl)

    ax = nexttile(tl);
    hold(ax,'on');

    % faint full path for context, bright live trace on top
    plot(ax,xFull,yFull,'Color',[0.35 0.35 0.4],'LineWidth',1);
    ln = plot(ax,NaN,NaN,'Color',col,'LineWidth',2);
    mk = plot(ax,NaN,NaN,'o','MarkerFaceColor',col,'MarkerEdgeColor','w');

    set(ax,'Color',[0.1 0.1 0.14], ...
        'XColor',[0.8 0.8 0.85],'YColor',[0.8 0.8 0.85], ...
        'GridColor',[0.6 0.6 0.65],'GridAlpha',0.25);
    grid(ax,'on');
    title(ax,ttl,'Color','w','FontSize',10);
    xlabel(ax,xl,'Color',[0.85 0.85 0.9]);
    ylabel(ax,yl,'Color',[0.85 0.85 0.9]);

    xr = [min(xFull) max(xFull)];
    yr = [min(yFull) max(yFull)];
    pad = 0.05*max(diff(yr),eps);
    xlim(ax,xr);
    ylim(ax,[yr(1)-pad yr(2)+pad]);

end