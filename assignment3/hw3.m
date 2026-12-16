%% EQUATIONS OF MOTION (dynamic model)

clear; clc; close all;

plot_figures = false;

syms a alpha d theta q1 q2 q3 dq1 dq2 dq3 ddq1 ddq2 ddq3 real
syms t Q1(t) Q2(t) Q3(t) tau1(t) tau2(t) tau3(t)

q   = [q1; q2; q3];
Q   = [Q1; Q2; Q3];
dq  = [dq1;  dq2;  dq3];
ddq = [ddq1; ddq2; ddq3];
tau = [tau1; tau2; tau3];

%% ---------------------------------- ASSIGNMENT 1 & 2 ---------------------------------- %%

q_test       = [-0.3 0.2 pi/2];   

robot = importrobot("../00001_PRR_xyx TOMMASO DELUCCHI.urdf"); 
config = homeConfiguration(robot);                              
if plot_figures
figure("Name","HOME CONFIGURATION");
show(robot,config);                                             
end

config(1).JointPosition = q_test(1); % [-0.5,0]
config(2).JointPosition = q_test(2); % [-3.14, 3.14]
config(3).JointPosition = q_test(3); % [-3.14, 3.14]

if (config(1).JointPosition > 0 || config(1).JointPosition < -0.5)
    error("Prismatic joint exceeds its limits. Try with different values");
else
    if plot_figures
    figure("Name","USER SELECTED CONFIGURATION")
    show(robot,config);
    end
end

if plot_figures
figure;
dh_frames = imread('../dh_frames.png');
imshow(rot90(dh_frames,3));
end

A = [cos(theta) -sin(theta)*cos(alpha)   sin(theta)*sin(alpha)  a*cos(theta);
    sin(theta)   cos(theta)*cos(alpha)  -cos(theta)*sin(alpha)  a*sin(theta); 
    0            sin(alpha)              cos(alpha)             d;
    0            0                       0                      1];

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

A0_1 = subs(A,[a alpha d theta],dh_table(1,:));
A1_2 = subs(A,[a alpha d theta],dh_table(2,:));
A2_3 = subs(A,[a alpha d theta],dh_table(3,:));
AB_EE = AB_0*A0_1*A1_2*A2_3*A3_EE;
AB_1 = AB_0*A0_1;
AB_2 = AB_1*A1_2;
AB_3 = AB_2*A2_3;

AB_EE_matFun = matlabFunction(AB_EE);
AB_1_matFun = matlabFunction(AB_1);
AB_2_matFun = matlabFunction(AB_2);
AB_3_matFun = matlabFunction(AB_3);

eq1 = simplify(AB_EE(1,4));  eq2 = simplify(AB_EE(2,4));  eq3 = simplify(AB_EE(3,4));
R = simplify(AB_EE(1:3,1:3));

yaw   = simplify(atan2(R(2,1), R(1,1)));
pitch = simplify(atan2(-R(3,1), sqrt(R(3,2)^2 + R(3,3)^2)));
roll  = simplify(atan2(R(3,2), R(3,3)));

z0 = AB_0(1:3,3);  z1 = AB_1(1:3,3);  z2 = AB_2(1:3,3);

pEE = AB_EE(1:3,4);  p0 = AB_0(1:3,4);  p1 = AB_1(1:3,4);  p2 = AB_2(1:3,4);

JG = simplify([z0           cross(z1,pEE-p1)     cross(z2,pEE-p2);
               zeros(3,1)         z1                    z2]);

m1 = 1; m2 = 1; m3 = 1; 
w = 0.036;  L1 = 0.5;   
r = 0.019;  h = 0.4;    

I1_1 = diag([1/12*m1*(L1^2 + w^2), 1/12*m1*(w^2 + w^2), 1/12*m1*(w^2 + L1^2)]); 
I2_2 = diag([1/2*m2*r^2, 1/12*m2*(3*r^2 + h^2), 1/12*m2*(3*r^2 + h^2)]);        
I3_3 = diag([1/2*m3*r^2, 1/12*m3*(3*r^2 + h^2), 1/12*m3*(3*r^2 + h^2)]);        

R1 = AB_1(1:3,1:3);  R2 = AB_2(1:3,1:3);  R3 = AB_3(1:3,1:3);

pc1_1 = [0;   -L1/2; 0; 1];
pc2_2 = [-h/2; 0;    0; 1];
pc3_3 = [-h/2; 0;    0; 1];

pc1 = AB_1*pc1_1;  pc1 = simplify(pc1(1:3)); 
pc2 = AB_2*pc2_2;  pc2 = simplify(pc2(1:3)); 
pc3 = AB_3*pc3_3;  pc3 = simplify(pc3(1:3)); 

pc1_matFun = matlabFunction(pc1); 
pc2_matFun = matlabFunction(pc2); 
pc3_matFun = matlabFunction(pc3); 

z0 = AB_0(1:3,3);  z1 = AB_1(1:3,3);  z2 = AB_2(1:3,3);
p1 = AB_1(1:3,4);  p2 = AB_2(1:3,4);

JP1 = [z0, zeros(3,1), zeros(3,1)];
JO1 = zeros(3,3);

JP2 = simplify([z0, cross(z1, pc2 - p1), zeros(3,1)]);
JO2 = [zeros(3,1), z1, zeros(3,1)];

JP3 = simplify([z0, cross(z1, pc3 - p1), cross(z2, pc3 - p2)]);
JO3 = [zeros(3,1), z1, z2];

B1 = m1*(JP1.')*JP1 + (JO1.')*R1*I1_1*(R1.')*JO1;
B2 = m2*(JP2.')*JP2 + (JO2.')*R2*I2_2*(R2.')*JO2;
B3 = m3*(JP3.')*JP3 + (JO3.')*R3*I3_3*(R3.')*JO3;

B = simplify(B1 + B2 + B3);
B_matFun = matlabFunction(B); 

T_kin = simplify(1/2*(dq.')*B*dq);

g0 = [0; 0; -9.81];   
U1 = -m1*(g0.')*pc1;
U2 = -m2*(g0.')*pc2;
U3 = -m3*(g0.')*pc3;
U = simplify(U1 + U2 + U3);

%% ---------------------------------- ASSIGNMENT 3 ---------------------------------- %%

% So I can derive B and U w.r.t time (use B and U to derive w.r.t q)
B_Q = subs(B, [q1 q2 q3], [Q1 Q2 Q3]); 
U_Q = subs(U, [q1 q2 q3], [Q1 Q2 Q3]);

fprintf("--------------------------------------\n")
fprintf("B SYMBOLIC FORMULATION:\n\n");
disp(vpa(B_Q,4))
fprintf("--------------------------------------\n\n")

lagrangian = T_kin - U;
fprintf("LAGRANGIAN SYMBOLIC FORMULATION:\n\n");
disp(vpa(lagrangian,4))
fprintf("--------------------------------------\n\n")

% dL/dq'
term1 = B*dq;
fprintf("TERM 1:\n\n");
disp(vpa(term1,4))
fprintf("--------------------------------------\n\n")

% d/dt * dL/dq' - 1) Find B_d which is the derivative of B w.r.t time
B_d = diff(B_Q,t);
fprintf("Time derivative of B:\n\n");
disp(vpa(B_d,4))
fprintf("--------------------------------------\n\n")

% d/dt * B*q' = B'*q' + B*q''
term2 = simplify(B_Q*ddq + B_d*dq);
fprintf("TERM 2:\n\n");
disp(vpa(term2,4))
fprintf("--------------------------------------\n\n")

% dL / dq
term3 = simplify(0.5.* [diff(dq'*B*dq, q1).'; diff(dq'*B*dq, q2).'; diff(dq'*B*dq, q3).'] - [ diff(U,q1).'; diff(U,q2).'; diff(U,q3).']);
term3 = subs(term3, [q1 q2 q3], [Q1 Q2 Q3]);
fprintf("TERM 3:\n\n");
disp(vpa(term3,4))
fprintf("--------------------------------------\n\n")

% Equation of motion
equationOfMotion = simplify(term2 - term3); 
equationOfMotion = subs(equationOfMotion, [diff(Q1,t) diff(Q2,t) diff(Q3,t)], [dq1 dq2 dq3]);
equationOfMotion = subs(equationOfMotion, [Q1 Q2 Q3], [q1 q2 q3]);

fprintf("EQUATION OF MOTION:\n\n");
disp(vpa(equationOfMotion,4))
fprintf("--------------------------------------\n\n")

%% EQUATION OF MOTION USING B - C - g


% Christoffel symbols to extract C

C = sym(zeros(3,3));
for i=1:3
    for j=1:3
        for k=1:3
            cijk = 0.5 * ( diff(B(i,j),q(k)) + diff(B(i,k),q(j)) - diff(B(j,k),q(i)) );
            C(i,j) = C(i,j) + cijk*dq(k);
        end
    end
end

g = jacobian(U, q).';

equationOfMotion_option2 = B*ddq + C*dq + g == tau;

if ~isequal(simplify(equationOfMotion - (B*ddq + C*dq + g)), sym(zeros(3,1)))
    error("The two formulations of the equations of motion are different!")
end
fprintf("Lagrange equations and B*ddq + C*dq + g are the same\n")

%% CHECKS

% B_dot = derivative of B w.r.t time, written with  q and dq
B_dot = diff(B,q1)*dq1 + diff(B,q2)*dq2 + diff(B,q3)*dq3;
N = simplify(B_dot - 2*C);
if ~isequal(simplify(N + N.'), sym(zeros(3)))
    error("B_dot - 2C is not skew-symmetric!")
end
fprintf("B_dot - 2C is skew-symmetric\n")

tau_fun = matlabFunction(B*ddq + C*dq + g, 'Vars', {q, dq, ddq});

fprintf("Robot still in home configuration (tau = g):\n")
disp(tau_fun([0;0;0],[0;0;0],[0;0;0]))

fprintf("Robot still with q2 = pi/2 (tau = g):")
disp(tau_fun([0;pi/2;0],[0;0;0],[0;0;0]))

fprintf("Only ddq2 = 1 in home, without gravity (= 2nd column of B):\n")
disp(tau_fun([0;0;0],[0;0;0],[0;1;0]) - tau_fun([0;0;0],[0;0;0],[0;0;0]))









