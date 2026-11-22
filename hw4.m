%% 1) COMPUTE RNE FORMULATION - 2) COMPUTE REGRESSOR Y AND ESTIMATE THE PARAMETERS

clear; close all; clc;

syms q1 q2 q3 dq1 dq2 dq3 ddq1 ddq2 ddq3 tau1 tau2 tau3 real

q   = [q1; q2; q3];
dq  = [dq1;  dq2;  dq3];
ddq = [ddq1; ddq2; ddq3];
tau = [tau1; tau2; tau3];

%% ------------------------------ HW1 ------------------------------ %%
syms a alpha d theta real
A = [cos(theta) -sin(theta)*cos(alpha) sin(theta)*sin(alpha)  a*cos(theta);
    sin(theta) cos(theta)*cos(alpha)  -cos(theta)*sin(alpha) a*sin(theta); 
    0          sin(alpha)             cos(alpha)             d;
    0          0                      0                      1];

AB_0 = [0   0  1        0;    
        0  -1  0        0;
        1   0  0     0.15;
        0   0  0        1];

A3_EE = [0 0 1 0;
         1 0 0 0;
         0 1 0 0;
         0 0 0 1];

dh_table = [  0     pi/2  0.5+q1   0;  
              0.4  -pi/2       0  q2;  
              0.4      0       0  q3]; 

A0_1  = subs(A,[a alpha d theta],dh_table(1,:));
A1_2  = subs(A,[a alpha d theta],dh_table(2,:));
A2_3  = subs(A,[a alpha d theta],dh_table(3,:));
AB_EE = simplify(AB_0*A0_1*A1_2*A2_3*A3_EE);
AB_1  = simplify(AB_0*A0_1);
AB_2  = simplify(AB_1*A1_2);
AB_3  = simplify(AB_2*A2_3);

%% ------------------------------ HW2 ------------------------------ %%

m1 = 1; m2 = 1; m3 = 1; 
w = 0.036;  L1 = 0.5;   
r = 0.019;  h = 0.4;    

I1_1 = diag([1/12*m1*(L1^2 + w^2), 1/12*m1*(w^2 + w^2), 1/12*m1*(w^2 + L1^2)]); 
I2_2 = diag([1/2*m2*r^2, 1/12*m2*(3*r^2 + h^2), 1/12*m2*(3*r^2 + h^2)]);        
I3_3 = diag([1/2*m3*r^2, 1/12*m3*(3*r^2 + h^2), 1/12*m3*(3*r^2 + h^2)]);        

I1_1_steiner = I1_1 + m1*([0 L1/2 0]*[0; L1/2; 0]*eye(3,3) - [0;L1/2;0]*[0 L1/2 0]);
I2_2_steiner = I2_2 + m2*([-0.2 0 0]*[-0.2; 0; 0]*eye(3,3) - [-0.2;0;0]*[-0.2 0 0]);
I3_3_steiner = I3_3 + m3*([-0.2 0 0]*[-0.2; 0; 0]*eye(3,3) - [-0.2;0;0]*[-0.2 0 0]);

R1 = AB_1(1:3,1:3);  R2 = AB_2(1:3,1:3);  R3 = AB_3(1:3,1:3);

pc1_1 = [0; -L1/2; 0; 1];
pc2_2 = [-h/2; 0; 0; 1];
pc3_3 = [-h/2; 0; 0; 1];

pc1 = AB_1*pc1_1; pc1 = simplify(pc1(1:3));
pc2 = AB_2*pc2_2; pc2 = simplify(pc2(1:3));
pc3 = AB_3*pc3_3; pc3 = simplify(pc3(1:3));

z0 = AB_0(1:3,3);  z1 = AB_1(1:3,3);  z2 = AB_2(1:3,3);
p1 = AB_1(1:3,4);  p2 = AB_2(1:3,4);

JP1 = [z0, zeros(3,1), zeros(3,1)];
JO1 = zeros(3,3);
JP2 = simplify([z0, cross(z1, pc2 - p1), zeros(3,1)]);
JO2 = [zeros(3,1), z1, zeros(3,1)];
JP3 = simplify([z0, cross(z1, pc3 - p1), cross(z2, pc3 - p2)]);
JO3 = [zeros(3,1), z1, z2];

B1_steiner = m1*(JP1.')*JP1 + (JO1.')*R1*I1_1_steiner*(R1.')*JO1;
B2_steiner = m2*(JP2.')*JP2 + (JO2.')*R2*I2_2_steiner*(R2.')*JO2;
B3_steiner = m3*(JP3.')*JP3 + (JO3.')*R3*I3_3_steiner*(R3.')*JO3;
B = simplify(B1_steiner + B2_steiner + B3_steiner);

B_noS = simplify( (JP1.')*JP1 + (JO1.')*R1*I1_1*(R1.')*JO1 + (JP2.')*JP2 + (JO2.')*R2*I2_2*(R2.')*JO2 + (JP3.')*JP3 + (JO3.')*R3*I3_3*(R3.')*JO3 );
T_kin = simplify(1/2*(dq.')*B*dq);

g0 = [0; 0; -9.81];   

U1 = -m1*(g0.')*pc1;
U2 = -m2*(g0.')*pc2;
U3 = -m3*(g0.')*pc3;
U = simplify(U1 + U2 + U3);

%% ------------------------------ HW3 ------------------------------ %%

C = sym(zeros(3,3));
for i=1:3
    for j=1:3
        for k=1:3
            cijk = 0.5 * ( diff(B(i,j),q(k)) + diff(B(i,k),q(j)) - diff(B(j,k),q(i)) );
            C(i,j) = C(i,j) + cijk*dq(k);
        end
    end
end

C_noS = sym(zeros(3,3));
for i=1:3
    for j=1:3
        for k=1:3
            cijk = 0.5 * ( diff(B_noS(i,j),q(k)) + diff(B_noS(i,k),q(j)) - diff(B_noS(j,k),q(i)) );
            C_noS(i,j) = C_noS(i,j) + cijk*dq(k);
        end
    end
end

g = jacobian(U, q).';

%% ------------------------------ HW4 - PARTE 1 - RNE FORMULATION ------------------------------ %%

% FORWARD RECURSION

syms kr1 kr2 kr3 real

w0    = [0; 0; 0];    % w0 = wB -> I consider the base frame as the initial frame
w0_d  = [0; 0; 0];    % w0_d = wB_d
p0_dd = [0; 0; 9.81]; 
z0_B  = [1; 0; 0];
z_loc = [0; 0; 1];

r1_01 = [0.15; 0.5+q1; 0];
r2_12 = [0.4; 0; 0];
r3_23 = [0.4; 0; 0];

r1_1c1 = [0; -0.25; 0];
r2_2c2 = [-0.2; 0; 0];
r3_3c3 = [-0.2; 0; 0];

% i = 1 - LINK 1 - FRAME 1
R1_B = AB_1(1:3,1:3).';
w1 = R1_B*w0;
w1_d = R1_B * w0_d;
p1_dd = R1_B*p0_dd + cross(w1_d,r1_01) + cross(w1,cross(w1,r1_01)) + R1_B*ddq1*z0_B+ cross(2*dq1*w1,R1_B*z0_B);
pc1_dd = p1_dd + cross(w1_d,r1_1c1) + cross(w1,cross(w1,r1_1c1));
w0_d_m1 = w0_d + kr1*ddq1*z0_B + cross(kr1*dq1*w0,z0_B);

% i = 2 - LINK 2 - FRAME 2
R2_1 = A1_2(1:3,1:3).';
w2 = R2_1*w1 + R2_1*dq2*z_loc; 
w2_d = R2_1*w1_d + R2_1 * (ddq2*z_loc + cross(dq2*w1, z_loc));
p2_dd = R2_1*p1_dd + cross(w2_d,r2_12) + cross(w2,cross(w2,r2_12));
pc2_dd = p2_dd + cross(w2_d,r2_2c2) + cross(w2,cross(w2,r2_2c2));
w1_d_m2 = w1_d + kr2*ddq2*z_loc + cross(kr2*dq2*w1,z_loc);

% i = 3 - LINK 3 - FRAME 3
R3_2 = A2_3(1:3,1:3).';
w3 = R3_2*w2 + R3_2*dq3*z_loc;
w3_d = R3_2*w2_d + R3_2 * (ddq3*z_loc + cross(dq3*w2, z_loc));
p3_dd = R3_2*p2_dd + cross(w3_d,r3_23) + cross(w3,cross(w3,r3_23));
pc3_dd = p3_dd + cross(w3_d,r3_3c3) + cross(w3,cross(w3,r3_3c3));
w2_d_m3 = w2_d + kr3*ddq3*z_loc + cross(kr3*dq3*w2,z_loc);

% BACKWARD RECURSION

syms Im1 Im2 Im3 real % inertia of the rotors

f4  = [0; 0; 0];
mu4 = [0; 0; 0];

% i = 3 - LINK 3 - FRAME 3
R3_EE = A3_EE(1:3,1:3);
f3 = R3_EE*f4 + m3*pc3_dd;
mu3 = cross(-f3,r3_23+r3_3c3) + R3_EE*mu4 + cross(R3_EE*f4,r3_3c3) + I3_3_steiner*w3_d + cross(w3,I3_3_steiner*w3);

% i = 2 - LINK 2 - FRAME 2
R2_3 = A2_3(1:3,1:3);
f2 = R2_3*f3 + m2*pc2_dd;
mu2 = -cross(f2, r2_12 + r2_2c2) + R2_3*mu3 + cross(R2_3*f3, r2_2c2) + I2_2_steiner*w2_d + cross(w2, I2_2_steiner*w2) + kr3*ddq3*Im3*z_loc + kr3*dq3*Im3*cross(w2, z_loc);

% i = 1 - LINK 1 - FRAME 1
R1_2 = A1_2(1:3,1:3);
f1 = R1_2*f2 + m1*pc1_dd;
mu1 = -cross(f1, r1_01 + r1_1c1) + R1_2*mu2 + cross(R1_2*f2, r1_1c1) + I1_1_steiner*w1_d + cross(w1, I1_1_steiner*w1) + kr2*ddq2*Im2*z_loc + kr2*dq2*Im2*cross(w1, z_loc);

% JOINT TORQUES: component along the joint axis z_{i-1}, written in frame i
tau1_NE = f1.'  * (R1_B*z0_B)  + kr1*Im1*(w0_d_m1.'*z0_B);     % prismatic: force
tau2_NE = mu2.' * (R2_1*z_loc) + kr2*Im2*(w1_d_m2.'*z_loc);    % revolute: moment
tau3_NE = mu3.' * (R3_2*z_loc) + kr3*Im3*(w2_d_m3.'*z_loc);    % revolute: moment

tau_NE = simplify([tau1_NE; tau2_NE; tau3_NE]);
fprintf("TAU values found with Newton-Euler model\n\n")
disp(vpa(tau_NE,4))

% CHECK: NEWTON-EULER vs LAGRANGE (no motors)
tau_NE_noMotors = simplify(subs(tau_NE, [kr1 kr2 kr3 Im1 Im2 Im3], [0 0 0 0 0 0]));
fprintf("Difference between Newton-Euler and Lagrange:\n")
disp(simplify(tau_NE_noMotors - (B*ddq + C*dq + g)))


%% ------------------------------ HW4 - PARTE 2 - PARAMETER IDENTIFICATION ------------------------------ %%

% 10 dynamic parameters for each link
syms m1 m1_c1x m1_c1y m1_c1z I1_xx I1_xy I1_xz I1_yy I1_yz I1_zz real
syms m2 m2_c2x m2_c2y m2_c2z I2_xx I2_xy I2_xz I2_yy I2_yz I2_zz real
syms m3 m3_c3x m3_c3y m3_c3z I3_xx I3_xy I3_xz I3_yy I3_yz I3_zz real

theta1 = [m1; m1_c1x; m1_c1y; m1_c1z; I1_xx; I1_xy; I1_xz; I1_yy; I1_yz; I1_zz];
theta2 = [m2; m2_c2x; m2_c2y; m2_c2z; I2_xx; I2_xy; I2_xz; I2_yy; I2_yz; I2_zz];
theta3 = [m3; m3_c3x; m3_c3y; m3_c3z; I3_xx; I3_xy; I3_xz; I3_yy; I3_yz; I3_zz];
theta = [theta1; theta2; theta3]; % column vector 30 x 1

% True dynamic parameters, same order as theta:
theta_true = [1;    0; -0.25;  0;  I1_1_steiner(1,1); 0; 0; I1_1_steiner(2,2); 0; I1_1_steiner(3,3);
              1; -0.2;     0;  0;  I2_2_steiner(1,1); 0; 0; I2_2_steiner(2,2); 0; I2_2_steiner(3,3);
              1; -0.2;     0;  0;  I3_3_steiner(1,1); 0; 0; I3_3_steiner(2,2); 0; I3_3_steiner(3,3)];

fprintf("--------------------------------------------------------\n")
fprintf("This is the vector containing all the dynamic parameters:\n")
disp(theta.')
fprintf("--------------------------------------------------------\n")

% 1) Let's write again T_kin and U for each link, this time by making explicit the dynamic parameters

g0 = [0; 0; -9.81]; % gravity in the base frame


% LINK 1 - T_kin1 - U1
pB_1 = AB_1(1:3,4);                  % Origin of frame 1 w.r.t frame Base
p1_1 = AB_1(1:3,1:3).'*pB_1;         % Origin of frame 1 written w.r.t frame 1
pB_1_dot = jacobian(pB_1,q)*dq;      % dpB_1/dt = dpB_1/dq * dq/dt
p1_1_dot = AB_1(1:3,1:3).'*pB_1_dot; % pB_1_dot w.r.t its local frame

I1_1 = [ I1_xx -I1_xy -I1_xz;
        -I1_xy  I1_yy -I1_yz;
        -I1_xz -I1_yz  I1_zz];

S_w1 = [   0       -w1(3)   w1(2);
          w1(3)      0     -w1(1);
         -w1(2)     w1(1)     0];

T_kin1 = 0.5*m1*(p1_1_dot.'*p1_1_dot) + (p1_1_dot.')*S_w1*[m1_c1x; m1_c1y; m1_c1z] + 0.5*w1.'*I1_1*w1;

% LINK 2 - T_kin2 - U2
pB_2     = AB_2(1:3,4);
p2_2     = AB_2(1:3,1:3).'*pB_2;
pB_2_dot = jacobian(pB_2,q)*dq;
p2_2_dot = AB_2(1:3,1:3).'*pB_2_dot;

I2_2 = [ I2_xx -I2_xy -I2_xz;
        -I2_xy  I2_yy -I2_yz;
        -I2_xz -I2_yz  I2_zz];

S_w2 = [   0     -w2(3)   w2(2);
          w2(3)     0    -w2(1);
         -w2(2)   w2(1)     0];

T_kin2 = 0.5*m2*(p2_2_dot.'*p2_2_dot) + (p2_2_dot.')*S_w2*[m2_c2x; m2_c2y; m2_c2z] + 0.5*w2.'*I2_2*w2;

% LINK 3
pB_3     = AB_3(1:3,4);
p3_3     = AB_3(1:3,1:3).'*pB_3;
pB_3_dot = jacobian(pB_3,q)*dq;
p3_3_dot = AB_3(1:3,1:3).'*pB_3_dot;

I3_3 = [ I3_xx -I3_xy -I3_xz;
        -I3_xy  I3_yy -I3_yz;
        -I3_xz -I3_yz  I3_zz];

S_w3 = [   0     -w3(3)   w3(2);
         w3(3)     0     -w3(1);
        -w3(2)    w3(1)     0];

T_kin3 = 0.5*m3*(p3_3_dot.'*p3_3_dot) + (p3_3_dot.')*S_w3*[m3_c3x; m3_c3y; m3_c3z] + 0.5*w3.'*I3_3*w3;


g1_B = AB_1(1:3,1:3).'*g0;   % Gravity written w.r.t. frame 1
g2_B = AB_2(1:3,1:3).'*g0;
g3_B = AB_3(1:3,1:3).'*g0;

U1 = -m1*(g1_B.'*p1_1) - g1_B.'*[m1_c1x; m1_c1y; m1_c1z];
U2 = -m2*(g2_B.'*p2_2) - g2_B.'*[m2_c2x; m2_c2y; m2_c2z];
U3 = -m3*(g3_B.'*p3_3) - g3_B.'*[m3_c3x; m3_c3y; m3_c3z];


% 2) Extract aTi and aUi
% Exploiting the linearity in the parameters, collecting w.r.t theta-i is the same as finding the jacobian

aT1 = simplify(jacobian(T_kin1, theta1).');   % 10x1
aT2 = simplify(jacobian(T_kin2, theta2).');  
aT3 = simplify(jacobian(T_kin3, theta3).');   

aU1 = simplify(jacobian(U1, theta1).');       
aU2 = simplify(jacobian(U2, theta2).');       
aU3 = simplify(jacobian(U3, theta3).'); 

fprintf("aT1 = ")
disp(vpa(aT1.',4))
fprintf("aT2 = ")
disp(vpa(aT2.',4))
fprintf("aT3 = ")
disp(vpa(aT3.',4))
fprintf("aU1 = ")
disp(vpa(aU1.',4))
fprintf("aU2 = ")
disp(vpa(aU2.',4))
fprintf("aU3 = ")
disp(vpa(aU3.',4))
fprintf("--------------------------------------------------------\n")

aT = [aT1 aT2 aT3];
aU = [aU1 aU2 aU3];

% 3) Apply formulas at slide 13, to find each yij and build the regressor matrix Y

% [tau1; tau2; tau3] = Y * theta
Y = sym(zeros(3,30));
for i=1:3
    for j=1:3
        dT_ddq = diff(aT(:,j), dq(i));
        yij = jacobian(dT_ddq, q)*dq + jacobian(dT_ddq, dq)*ddq - diff(aT(:,j), q(i)) + diff(aU(:,j), q(i));        
        Y(i,10*(j-1)+1:10*j) = yij.';
    end
end

Y = simplify(Y);
fprintf("The regressor matrix Y is\n")
disp(vpa(Y,4))

% 4) CHECK OF THE REGRESSOR: Y*theta_true must give the same torques as Lagrange

tau_Y = Y*theta_true;
fprintf("Difference between Y*theta_true and Lagrange (must be zero):\n")
disp(vpa(simplify(tau_Y - (B_noS*ddq + C_noS*dq + g)), 4))


%% PARAMETER IDENTIFICATION

Y_fun = matlabFunction(Y, 'Vars', {q, dq, ddq}); % So that substitutions are faster

% Define time vector for the evaluations of the trajectories
tf = 20;
Fs = 1000;
time_vector = 0:1/Fs:tf;

N = length(time_vector);
X = zeros(3*N, 30);       % Placeholder for Y at each time instant. Y is 3x30 --> 3N x 30 the total one

% Create exciting trajectories (from the paper Fourier is used, sum of sine waves)

q1_val    = -0.25 + 0.15*sin(0.5.*time_vector) + 0.05*sin(1.7.*time_vector);
q1_d_val  = 0.15*0.5*cos(0.5.*time_vector) + 0.05*1.7*cos(1.7.*time_vector);
q1_dd_val = -0.15*0.5*0.5*sin(0.5.*time_vector) - 0.05*1.7*1.7*sin(1.7.*time_vector);

q2_val    = 1.5*sin(0.7.*time_vector) + 1.1*sin(2.3.*time_vector);
q2_d_val  = 1.5*0.7*cos(0.7.*time_vector) + 1.1*2.3*cos(2.3.*time_vector);
q2_dd_val = -1.5*0.7*0.7*sin(0.7.*time_vector) - 1.1*2.3*2.3*sin(2.3.*time_vector);

q3_val    = 0.5*sin(1.2.*time_vector) + 0.9*sin(0.4.*time_vector);
q3_d_val  = 0.5*1.2*cos(1.2.*time_vector) + 0.9*0.4*cos(0.4.*time_vector);
q3_dd_val = -0.5*1.2*1.2*sin(1.2.*time_vector) - 0.9*0.4*0.4*sin(0.4.*time_vector);

% Cycle on each time instant to extract Y(tk)

for k = 1:length(time_vector)
    qk   = [q1_val(k); q2_val(k); q3_val(k)];
    dqk  = [q1_d_val(k); q2_d_val(k); q3_d_val(k)];
    ddqk = [q1_dd_val(k); q2_dd_val(k); q3_dd_val(k)];
    Yk   = Y_fun(qk, dqk, ddqk);

    X(3*(k-1)+1:3*k, :) = Yk;
end

fprintf("Size of matrix X: %d x %d\n", size(X,1), size(X,2))
fprintf("The rank of X is: %d\n", rank(X))

% If I had available current encoders I could have computed the torques without using the model
% I add gaussian noise to mimic uncertainty
% Estimation algorithm will work always with X and T, not theta_true
sigma = 0.05;
T = X*theta_true + sigma*randn(3*N,1);

% Problem: X has rank = 11 -> I cannot compute the inverse -> I need to remove columns all set to 0, and linearly dependent columns, 
% such that rank X = columns of X -> then I can compute the inverse and find theta_base representing base parameters, linear combination 
% of the starting 30 parameters

zero_cols = find(vecnorm(X) == 0) ;     % parameters that never appear

% Remove dependent columns (they do not change rank of matrix)
indep = [];
for j = 1:30 % For each column
    if rank(X(:, [indep j])) > length(indep)
        indep = [indep j];        % column j adds new information: keep it
    end
end
dep = setdiff(1:30, indep);       % all the other columns

theta_base_est = X(:,indep) \ T;  % If X is not squared, \ operator uses least square technique
