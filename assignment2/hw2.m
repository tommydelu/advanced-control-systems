%% COMPUTE KINETIC AND POTENTIAL ENERGY OF THE 3-DOF MANIPULATOR (RIGID BODY)

clear; clc; close all;

plot_figures = true;
save_figs    = false;
fig_name     = 1;

syms a alpha d theta q1 q2 q3 dq1 dq2 dq3 real

dq = [dq1; dq2; dq3];

%% ---------------------------------- ASSIGNMENT 1 ---------------------------------- %%

q_test       = [-0.3 0.2 pi/2];   
desired_pose = [0.2 0.2 0.2];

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

JA = simplify(jacobian([eq1, eq2, eq3, yaw, pitch, roll], [q1 q2 q3]));

JG = simplify([z0           cross(z1,pEE-p1)     cross(z2,pEE-p2);
               zeros(3,1)         z1                    z2]);

if ~isequal(simplify(JA(1:3,1:3) - JG(1:3,1:3)), sym(zeros(3)))
    error("The positional part of the two Jacobians must be the same")
end

JA_matFun = matlabFunction(JA);
JG_matFun = matlabFunction(JG);

JA_num = double(subs(JA, [q1 q2 q3], [config(1).JointPosition, config(2).JointPosition, config(3).JointPosition]));

T = [0  -sin(yaw)  cos(yaw)*cos(pitch);
     0   cos(yaw)  sin(yaw)*cos(pitch);
     1   0        -sin(pitch)];

TA = simplify([eye(3) zeros(3); zeros(3) T]);

%% ---------------------------------- ASSIGNMENT 2 ---------------------------------- %%

% LINKS INERTIA MATRICES (used in rotational part of the kinetic energy)

m1 = 1; m2 = 1; m3 = 1; % mass of links (see URDF)
w = 0.036;  L1 = 0.5;   % link 1: box w x w x L1, long side along y1
r = 0.019;  h = 0.4;    % links 2 and 3: cylinders, axis along x2 and x3

% Inertia w.r.t. the CoM, expressed with the axes of frame i (constant and diagonal)
I1_1 = diag([1/12*m1*(L1^2 + w^2), 1/12*m1*(w^2 + w^2), 1/12*m1*(w^2 + L1^2)]); % Link 1- Look at frame 1
I2_2 = diag([1/2*m2*r^2, 1/12*m2*(3*r^2 + h^2), 1/12*m2*(3*r^2 + h^2)]);        % Link 2- Look at frame 2
I3_3 = diag([1/2*m3*r^2, 1/12*m3*(3*r^2 + h^2), 1/12*m3*(3*r^2 + h^2)]);        % Link 3- Look at frame 3

fprintf("-------------------------------------\n") % It's harder to rotate link 1 along x and z rather than y, the drawing confirms it
fprintf("LINK 1 - INERTIA MATRIX\n")
disp(I1_1)
fprintf("-------------------------------------\n") % It's harder to rotate link 2 along y and z rather than x
fprintf("LINK 2 - INERTIA MATRIX\n")
disp(I2_2)
fprintf("-------------------------------------\n") % = link 2
fprintf("LINK 3 - INERTIA MATRIX\n")
disp(I3_3)
fprintf("-------------------------------------\n")

% Rotation of each link frame w.r.t. the base. Use these to transform inertia w.r.t base
R1 = AB_1(1:3,1:3);  R2 = AB_2(1:3,1:3);  R3 = AB_3(1:3,1:3);

% POSITION OF THE CoM OF EACH LINK W.R.T. THE BASE

% CoM of each link expressed in its own frame (constant)
pc1_1 = [0;   -L1/2; 0; 1];
pc2_2 = [-h/2; 0;    0; 1];
pc3_3 = [-h/2; 0;    0; 1];

% CoM of each link expressed in the base frame (depends on q). Used in the jacobian
pc1 = AB_1*pc1_1;  pc1 = simplify(pc1(1:3)); % this one depends only on q1
pc2 = AB_2*pc2_2;  pc2 = simplify(pc2(1:3)); % this one depends on q1 and q2
pc3 = AB_3*pc3_3;  pc3 = simplify(pc3(1:3)); % depends on q1 q2 q3

fprintf("LINK 1 - CoM POSITION W.R.T THE BASE\n")
disp(pc1)
fprintf("-------------------------------------\n")

fprintf("LINK 2 - CoM POSITION W.R.T THE BASE\n")
disp(pc2)
fprintf("-------------------------------------\n")

fprintf("LINK 3 - CoM POSITION W.R.T THE BASE\n")
disp(pc3)
fprintf("-------------------------------------\n")

pc1_matFun = matlabFunction(pc1); % ex: pc1_matFun(-0.2)
pc2_matFun = matlabFunction(pc2); % ex: pc2_matFun(-0.2, 1.2)
pc3_matFun = matlabFunction(pc3); % ex: pc3_matFun(-0.2, 1.2, 2.8)

% PARTIAL JACOBIANS OF THE CoM OF EACH LINK

% If I move q1/q2/q3, how much pc1/pc2/pc3 will move? pc1 do not move if I move q2 or q3, this is the reasoning

z0 = AB_0(1:3,3);  z1 = AB_1(1:3,3);  z2 = AB_2(1:3,3);
p1 = AB_1(1:3,4);  p2 = AB_2(1:3,4);

% Link 1: only joint 1 (prismatic) moves it
JP1 = [z0, zeros(3,1), zeros(3,1)];
JO1 = zeros(3,3);

% Link 2: joints 1 and 2
JP2 = simplify([z0, cross(z1, pc2 - p1), zeros(3,1)]);
JO2 = [zeros(3,1), z1, zeros(3,1)];

% Link 3: all the joints
JP3 = simplify([z0, cross(z1, pc3 - p1), cross(z2, pc3 - p2)]);
JO3 = [zeros(3,1), z1, z2];

% Check: the linear part must be equal to the derivative of the CoM position
fprintf("ERROR BETWEEN PARTIAL JACOBIANS AND DERIVATIVE OF CoM POSITION\n")
disp(simplify(JP1 - jacobian(pc1, [q1 q2 q3])))
disp(simplify(JP2 - jacobian(pc2, [q1 q2 q3])))
disp(simplify(JP3 - jacobian(pc3, [q1 q2 q3])))
fprintf("--------------------\n")

%% KINETIC ENERGY

% Contribution of each link to the inertia matrix B(q): translational + rotational part.
B1 = m1*(JP1.')*JP1 + (JO1.')*R1*I1_1*(R1.')*JO1;
B2 = m2*(JP2.')*JP2 + (JO2.')*R2*I2_2*(R2.')*JO2;
B3 = m3*(JP3.')*JP3 + (JO3.')*R3*I3_3*(R3.')*JO3;

B = simplify(B1 + B2 + B3);
B_matFun = matlabFunction(B); % Use this to display B in a specific config

fprintf("INERTIA MATRIX B(q)\n")
disp(vpa(B,4))
fprintf("--------------------\n")

T_kin = simplify(1/2*(dq.')*B*dq);
fprintf("KINETIC ENERGY\n")
disp(vpa(T_kin,4))
fprintf("--------------------\n")

%% B CHECKS

% Let's check that the inertial matrix computed is symmetric, positive definite and configuration-dependent

fprintf("Size of B matrix: %d x %d\n", size(B,1), size(B,2))
if (size(B,1) ~= size(B,2))
    error("B is not a square matrix!")
end

if ~isequal(simplify(B - B.'), sym(zeros(3)))
    error("B is not symmetric!")
end

B_test1 = double(subs(B,[q1 q2 q3], [0 0 0]));
B_test2 = double(subs(B,[q1 q2 q3], [-0.2 0.3 0.5]));
B_test3 = double(subs(B,[q1 q2 q3], [-0.4 1.2 -2]));

eig_values_test1 = eig(B_test1);

fprintf("Eigenvalues of B - TEST 1:\n"); disp(eig_values_test1)
if any(eig_values_test1 <= 0)
    error("B is not positive definite!")
end

eig_values_test2 = eig(B_test2);
fprintf("Eigenvalues of B - TEST 2:\n"); disp(eig_values_test2)
if any(eig_values_test2 <= 0)
    error("B is not positive definite!")
end

eig_values_test3 = eig(B_test3);
fprintf("Eigenvalues of B - TEST 3:\n"); disp(eig_values_test3)
if any(eig_values_test3 <= 0)
    error("B is not positive definite!")
end

if isequal(B_test1, B_test2)
    error("B does not depend on the configuration!")
end
fprintf("B is symmetric, positive definite and configuration-dependent\n\n")

% Check that if v = [0 0 0] then T_kin = 0
T_kin_zero_vels = double(subs(T_kin,[dq1 dq2 dq3], [0 0 0]));

if (T_kin_zero_vels ~= 0)
    error("Kinetic energy is not zero when it should be!")
end

%% POTENTIAL ENERGY (see slide 20)

g0 = [0; 0; -9.81];   % gravity in the base frame (column vector)

U1 = -m1*(g0.')*pc1;
U2 = -m2*(g0.')*pc2;
U3 = -m3*(g0.')*pc3;
U = simplify(U1 + U2 + U3);

fprintf("POTENTIAL ENERGY\n")
disp(vpa(U,4))
fprintf("--------------------\n")

fprintf("Total energy of the manipulator\n")
disp(vpa(T_kin + U, 4))