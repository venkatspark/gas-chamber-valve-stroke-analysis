clear;clc;close all

gamma = 1.4;
R = 287;

d = 0.010; %orifice dia, m
Cd = 0.95;
V1 = 22.4e-3; %tank volume
V2 = 7e-3; %dump volume

Pcrit = (2/(gamma+1))^(gamma/(gamma-1));
ksc2Pa = 98066.5;

%air critical properties + acentric factor, needed for PR
Tc = 132.5;
Pc = 3.77e6;
omega = 0.035;
cp0 = gamma*R/(gamma-1); %ideal gas cp, used as the one remaining
                          %approximation in the real-gas isentropic ODE

Pab_raw = load('Pab Data.txt');
P2_raw = load('P2 Data.txt');

tab = Pab_raw(:,1);
Pab = Pab_raw(:,2)*ksc2Pa;

t2 = P2_raw(:,1);
P2r = P2_raw(:,2)*ksc2Pa;

t0 = max(tab(1),t2(1));
tf = min(tab(end),t2(end));
t = linspace(t0,tf,150)';

P1_us = interp1(tab,Pab,t,'pchip');
P2_us = interp1(t2,P2r,t,'pchip');

P1 = smoothdata(P1_us,'sgolay',17);
P2 = smoothdata(P2_us,'sgolay',17);

dP1dt = gradient(P1,t);
dP2dt = gradient(P2,t);

%--- case 1: fully ideal gas, including T1 from the ideal isentropic
%relation (closed form, Pv^gamma = const) ---
T1i = 293;
T1_id = T1i*(P1/P1(1)).^((gamma-1)/gamma);

m1_id = P1.*V1./(R*T1_id);
mdot1_id = -gradient(m1_id,t);
mdot2_id = (V2./(gamma*R*T1_id)).*dP2dt;
    
%--- case 2: fully real gas ---
%T1 here is NOT the ideal power-law formula - it's obtained by
%actually integrating the real-gas isentropic relation, ds=0, using
%the peng-robinson EOS for (dv/dT)_P. this replaces Pv^gamma=const
%(which assumes ideal gas) with the true real-gas isentropic path.
%cp is kept at its ideal-gas value cp0 - a real-gas cp departure
%correction would need a further derivative layer beyond scope here.
odefun = @(tt,T) T1_ode(tt,T,R,Tc,Pc,omega,cp0,t,P1,dP1dt);
[~,T1_rg] = ode45(odefun,t,T1i);

Z1_rg = zeros(size(t));
Z2_rg = zeros(size(t));

for i = 1:length(t)
    Z1_rg(i) = get_Z_PR(P1(i),T1_rg(i),R,Tc,Pc,omega);
    %Z2 uses T1_rg as a stand-in for the incoming gas temperature,
    %since T2 itself cancelled out of the energy balance and isn't
    %separately known - an approximation, not a derived quantity
    Z2_rg(i) = get_Z_PR(P2(i),T1_rg(i),R,Tc,Pc,omega);
end

m1_rg = P1.*V1./(Z1_rg.*R.*T1_rg);
mdot1_rg = -gradient(m1_rg,t);

dP2overZ2dt = gradient(P2./Z2_rg,t);
mdot2_rg = (V2./(gamma*R.*T1_rg)).*dP2overZ2dt;

mdot_id = mdot1_id + mdot2_id;
mdot_rg = mdot1_rg + mdot2_rg;

%stroke - each case now uses its own T1 (ideal or real) consistently,
%including inside the flow equation G, not just the mass balance
stroke_id = stroke_calc(mdot_id,P1,P2,T1_id,gamma,R,Cd,d,Pcrit);
stroke_rg = stroke_calc(mdot_rg,P1,P2,T1_rg,gamma,R,Cd,d,Pcrit);

%graph 1 - stroke, both cases
figure
plot(t,stroke_id*1000,'Color',[0.929 0.694 0.125],'LineStyle',':','LineWidth',2)
hold on
plot(t,stroke_rg*1000,'Color',[0.2 0.8 0.2],'LineStyle','-','LineWidth',2)
xlabel('Time (s)')
ylabel('Stroke (mm)')
title('Valve Stroke vs Time - Ideal vs Real Gas')
legend('Ideal gas','Real gas (PR)','Location','best')
grid on

%graph 2 - pab and p2
figure
yyaxis left
plot(t,P1/ksc2Pa,'LineWidth',2)
ylabel('Pab (ksc)')

yyaxis right
plot(t,P2/ksc2Pa,'LineWidth',2)
ylabel('P2 (ksc)')

xlabel('Time (s)')
title('Pab and P2 vs Time')
grid on

%graph 3 - mdot1, mdot2, mdot avg - both cases
figure
plot(t,mdot1_id,'Color',[0.2 0.8 0.2],'LineStyle',':','LineWidth',2)
hold on
plot(t,mdot2_id,'Color',[0.85 0.325 0.098],'LineStyle',':','LineWidth',2)
plot(t,mdot_id,'Color',[0.929 0.694 0.125],'LineStyle',':','LineWidth',2)

plot(t,mdot1_rg,'Color',[0.2 0.8 0.2],'LineStyle','-','LineWidth',2)
plot(t,mdot2_rg,'Color',[0.85 0.325 0.098],'LineStyle','-','LineWidth',2)
plot(t,mdot_rg,'Color',[0.929 0.694 0.125],'LineStyle','-','LineWidth',2)

xlabel('Time (s)')
ylabel('mdot (kg/s)')
title('Mass Flow Rate - Ideal (dotted) vs Real Gas (solid)')
legend('mdot1 ideal','mdot2 ideal','mdot avg ideal', ...
    'mdot1 real','mdot2 real','mdot avg real','Location','best')
grid on

function stroke = stroke_calc(mdot,P1,P2,T1,gamma,R,Cd,d,Pcrit)
stroke = zeros(size(P1));

for i = 1:length(P1)

    if P1(i) <= P2(i)
        continue
    end

    r = P2(i)/P1(i);

    if r > Pcrit
        G = P1(i)*sqrt((2*gamma)/(R*T1(i)*(gamma-1))*(r^(2/gamma)-r^((gamma+1)/gamma)));
    else
        G = P1(i)*sqrt(gamma/(R*T1(i)))*(2/(gamma+1))^((gamma+1)/(2*(gamma-1)));
    end

    if G < 1e-9 || mdot(i) <= 0
        continue
    end

    A = mdot(i)/(Cd*G);
    stroke(i) = A/(pi*d);

end

stroke = max(stroke,0);
end

function Z = get_Z_PR(P,T,R,Tc,Pc,omega)
Tr = T/Tc;
kappa = 0.37464 + 1.54226*omega - 0.26992*omega^2;
alpha = (1 + kappa*(1-sqrt(Tr)))^2;

a = 0.45724*(R^2*Tc^2/Pc)*alpha;
b = 0.07780*R*Tc/Pc;

A = a*P/(R^2*T^2);
B = b*P/(R*T);

coeffs = [1, -(1-B), (A - 3*B^2 - 2*B), -(A*B - B^2 - B^3)];
r = roots(coeffs);

tol = 1e-6;
real_roots = r(abs(imag(r)) < tol);

if isempty(real_roots)
    [~,idx] = min(abs(imag(r)));
    Z = real(r(idx));
else
    Z = max(real_roots);
end
end

function v = get_v_PR(P,T,R,Tc,Pc,omega)
Z = get_Z_PR(P,T,R,Tc,Pc,omega);
v = Z*R*T/P;
end

function dTdt = T1_ode(tt,T,R,Tc,Pc,omega,cp0,tgrid,Pgrid,dPdtgrid)
%real-gas isentropic relation: dT/dP = T*(dv/dT)_P / cp
%(dv/dT)_P obtained numerically from the PR equation of state itself,
%rather than an ideal-gas closed-form power law
P = interp1(tgrid,Pgrid,tt,'pchip');
dPdt = interp1(tgrid,dPdtgrid,tt,'pchip');

eps = 0.05;
v_plus = get_v_PR(P,T+eps,R,Tc,Pc,omega);
v_minus = get_v_PR(P,T-eps,R,Tc,Pc,omega);
dvdT = (v_plus - v_minus)/(2*eps);

dTdt = T*dvdT/cp0*dPdt;
end