%% Derivatives_Generation_via_Symbolic.m
%
% Generates analytic Jacobians via MATLAB Symbolic Toolbox and exports
% them as optimised .m functions using matlabFunction().
%
% Each section is self-contained: it declares its own symbolic variables,
% builds the expression of interest, computes the Jacobian, and writes the
% output file.  Sections can therefore be run independently.
%
% Generated functions (all saved to the current working directory):
%
%   dwrda_symbolic         - d(omega_rel_dot)/d(a)          [Section 1]
%   da_rel2da_symbolic     - d(a_rel2)/d(a_rel1)            [Section 2]
%   dp_CTda_symbolic       - d(p_CT)/d(a)                   [Section 3]
%   dTdst_symbolic         - d(T_ch1)/d(ss_t)               [Section 4]
%   dTda_symbolic          - d(T_ch1)/d(a_ch1)              [Section 5]
%   dp_camdst_symbolic     - d(p_cam_ch1)/d(ss_t)           [Section 6]
%   dp_camda_symbolic      - d(p_cam_ch1)/d(a_ch1)          [Section 7]
%   dp_c2da_symbolic       - d(p_cam_ch2)/d(a_rel1)         [Section 8]
%   dp_c2dss_t_symbolic    - d(p_cam_ch2)/d(ss_t)           [Section 9]
%   dp_c2da_ch1_symbolic   - d(p_cam_ch2)/d(a_ch1)          [Section 10]
%   dp_c2da_ch2_symbolic   - d(p_cam_ch2)/d(a_ch2)          [Section 11]
%   dTdst_ch2_symbolic     - d(T_ch2)/d(ss_t)               [Section 12]
%   dzdach1_ch2_symbolic   - d([T;a_rel2])/d(a_ch1)         [Section 13]
%   dzdach2_ch2_symbolic   - d([T;a_rel2])/d(a_ch2)         [Section 14]
%
% Quaternion convention:
%   q = [w; x; y; z]  (scalar-first)
%
% Orientation-error parameterisation:
%   dq(a) = 1/sqrt(4 + ||a||^2) * [2; a]
%   q_est = dq(a) (*) q_ref          where (*) denotes quaternion product


%% Section 1 – d(omega_rel_dot)/d(a)   ->   dwrda_symbolic

clear; syms Jc [3 3] real
syms Jt [3 3] real
syms qr_ref [4 1] real
syms tauc  [3 1] real
syms wc    [3 1] real
syms wrel  [3 1] real
syms a     [3 1] real

dq   = 1/sqrt(4 + a(1)^2 + a(2)^2 + a(3)^2) * [2; a];
qrel = quatprod(dq, qr_ref);

qv     = qrel(2:4);
qcross = skew(qv);
R_CT   = (qrel(1)^2 - transpose(qv)*qv)*eye(3) + 2*qv*transpose(qv) - 2*qrel(1)*qcross;

dwreldt = inv(Jc)*(tauc - cross(wc, Jc*wc)) ...
        - cross(wc, wrel) ...
        + R_CT*((inv(Jt))*cross(transpose(R_CT)*(wc - wrel), Jt*transpose(R_CT)*(wc - wrel)));

dwrda = jacobian(dwreldt, a);
matlabFunction(dwrda, ...
    'File', fullfile(cd, 'dwrda_symbolic'), ...
    'Vars', {qr_ref, a, wc, wrel, Jt, Jc, tauc}, ...
    'Optimize', true);


%% Section 2 – d(a_rel2)/d(a_rel1)   ->   da_rel2da_symbolic

clear
syms ar11 ar12 ar13 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms qr21 qr22 qr23 qr24 real

a_rel1  = [ar11; ar12; ar13];
qr_ref1 = [qr11; qr12; qr13; qr14];
qi1     = [qi11; qi12; qi13; qi14];
qi2     = [qi21; qi22; qi23; qi24];
qr_ref2 = [qr21; qr22; qr23; qr24];

dq    = quatdq(a_rel1);
q_C1T = quatprod(dq, qr_ref1);

qq    = quatprod(q_C1T, quatinv_sym(qi1));

q_C2T = quatprod(qq, qi2);

dq2   = quatprod(quatinv_sym(qr_ref2), q_C2T);
a_rel2 = 2 * dq2(2:4) / dq2(1);

dzda = jacobian(a_rel2, a_rel1);
matlabFunction(dzda, ...
    'File', fullfile(cd, 'da_rel2da_symbolic'), ...
    'Vars', {a_rel1, qr_ref1, qi1, qi2, qr_ref2});


%% Section 3 – d(p_CT)/d(a)   ->   dp_CTda_symbolic

clear
syms p1 p2 p3 real
syms q1 q2 q3 q4 real
syms a1 a2 a3 real

p_BF   = [p1; p2; p3];
qr_ref = [q1; q2; q3; q4];
a      = [a1; a2; a3];

dq   = quatdq(a);
qrel = quatprod(dq, qr_ref);

qv     = qrel(2:4);
qcross = skew(qv);
R_CT   = (qrel(1)^2 - transpose(qv)*qv)*eye(3) + 2*qv*transpose(qv) - 2*qrel(1)*qcross;
p_CT   = R_CT * p_BF;

dp_CTda = jacobian(p_CT, a);
dp_CTda_symbolic = matlabFunction(dp_CTda, ...
    'File', fullfile(cd, 'dp_CTda_symbolic'), ...
    'Vars', {p_BF, qr_ref, a});


%% Section 4 – d(T_ch1)/d(ss_t)   ->   dTdst_symbolic

clear
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qc1 qc2 qc3 qc4 real
syms r1  r2  r3  real

ss_t     = [xt1; xt2; xt3; xt4; xt5; xt6];
q_chaser = [qc1; qc2; qc3; qc4];
r_chaser = [r1;  r2;  r3 ];

R_IL = lvlh2if(ss_t);
R_CI = Rot_quat([q_chaser(2); q_chaser(3); q_chaser(4); q_chaser(1)]);

T = -R_CI * R_IL * r_chaser;

dTdxt = jacobian(T, ss_t);
dTdst_symbolic = matlabFunction(dTdxt, ...
    'File', fullfile(cd, 'dTdst_symbolic'), ...
    'Vars', {ss_t, q_chaser, r_chaser});


%% Section 5 – d(T_ch1)/d(a_ch1)   ->   dTda_symbolic

clear
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qc1 qc2 qc3 qc4 real
syms r1  r2  r3  real
syms a1  a2  a3  real

ss_t    = [xt1; xt2; xt3; xt4; xt5; xt6];
q_ref   = [qc1; qc2; qc3; qc4];
r_chaser = [r1;  r2;  r3 ];
a       = [a1;  a2;  a3 ];

R_IL     = lvlh2if(ss_t);
dq       = quatdq(a);
q_chaser = quatprod(dq, q_ref);
R_CI     = Rot_quat([q_chaser(2); q_chaser(3); q_chaser(4); q_chaser(1)]);

T = -R_CI * R_IL * r_chaser;

dTda = jacobian(T, a);
dTda_symbolic = matlabFunction(dTda, ...
    'File', fullfile(cd, 'dTda_symbolic'), ...
    'Vars', {ss_t, q_ref, a, r_chaser});


%% Section 6 – d(p_cam_ch1)/d(ss_t)   ->   dp_camdst_symbolic

clear
syms q1 q2 q3 q4 real
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qc1 qc2 qc3 qc4 real
syms r1  r2  r3  real
syms p1  p2  p3  real

ss_t     = [xt1; xt2; xt3; xt4; xt5; xt6];
q_chaser = [qc1; qc2; qc3; qc4];
qr_ref   = [q1;  q2;  q3;  q4 ];
r_chaser = [r1;  r2;  r3 ];
p_TI     = [p1;  p2;  p3 ];

R_IL = lvlh2if(ss_t);
R_CI = Rot_quat([q_chaser(2); q_chaser(3); q_chaser(4); q_chaser(1)]);
R_CT = Rot_quat([qr_ref(2);   qr_ref(3);   qr_ref(4);   qr_ref(1)  ]);

p_cam = R_CT * p_TI - R_CI * R_IL * r_chaser;

dp_camdxt = jacobian(p_cam, ss_t);
dp_camdst_symbolic = matlabFunction(dp_camdxt, ...
    'File', fullfile(cd, 'dp_camdst_symbolic'), ...
    'Vars', {ss_t, p_TI, q_chaser, qr_ref, r_chaser});


%% Section 7 – d(p_cam_ch1)/d(a_ch1)   ->   dp_camda_symbolic

clear
syms q1 q2 q3 q4 real
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qc1 qc2 qc3 qc4 real
syms r1  r2  r3  real
syms p1  p2  p3  real
syms a1  a2  a3  real

ss_t    = [xt1; xt2; xt3; xt4; xt5; xt6];
q_ref   = [qc1; qc2; qc3; qc4];
qr_ref  = [q1;  q2;  q3;  q4 ];
r_chaser = [r1;  r2;  r3 ];
p_TI    = [p1;  p2;  p3 ];
a       = [a1;  a2;  a3 ];

R_IL     = lvlh2if(ss_t);
dq       = quatdq(a);
q_chaser = quatprod(dq, q_ref);
R_CI     = Rot_quat([q_chaser(2); q_chaser(3); q_chaser(4); q_chaser(1)]);
R_CT     = Rot_quat([qr_ref(2);   qr_ref(3);   qr_ref(4);   qr_ref(1)  ]);

p_cam = R_CT * p_TI - R_CI * R_IL * r_chaser;

dp_camda = jacobian(p_cam, a);
dp_camda_symbolic = matlabFunction(dp_camda, ...
    'File', fullfile(cd, 'dp_camda_symbolic'), ...
    'Vars', {ss_t, p_TI, q_ref, a, qr_ref, r_chaser});


%% Section 8 – d(p_cam_ch2)/d(a_rel1)   ->   dp_c2da_symbolic

clear
syms ar11 ar12 ar13 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms p1   p2   p3   real

a_rel1  = [ar11; ar12; ar13];
qr_ref1 = [qr11; qr12; qr13; qr14];
qi1     = [qi11; qi12; qi13; qi14];
qi2     = [qi21; qi22; qi23; qi24];
p_T     = [p1;   p2;   p3  ];

dq    = quatdq(a_rel1);
q_C1T = quatprod(dq, qr_ref1);
qq    = quatprod(q_C1T, quatinv_sym(qi1));
q_C2T = quatprod(qq, qi2);

R_C2T = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);
z     = R_C2T * p_T;

dzda = jacobian(z, a_rel1);
matlabFunction(dzda, ...
    'File', fullfile(cd, 'dp_c2da_symbolic'), ...
    'Vars', {p_T, qr_ref1, qi1, qi2, a_rel1});


%% Section 9 – d(p_cam_ch2)/d(ss_t)   ->   dp_c2dss_t_symbolic

clear
syms st1 st2 st3 st4 st5 st6 real
syms qi21 qi22 qi23 qi24 real
syms r1   r2   r3   real

ss_t  = [st1;  st2;  st3;  st4;  st5;  st6 ];
q_ch2 = [qi21; qi22; qi23; qi24];
r_ch2 = [r1;   r2;   r3  ];

R_IL  = lvlh2if(ss_t);
R_CI  = Rot_quat([q_ch2(2); q_ch2(3); q_ch2(4); q_ch2(1)]);
z     = -R_CI * R_IL * r_ch2;

dzdst = jacobian(z, ss_t);
matlabFunction(dzdst, ...
    'File', fullfile(cd, 'dp_c2dss_t_symbolic'), ...
    'Vars', {r_ch2, ss_t, q_ch2});


%% Section 10 – d(p_cam_ch2)/d(a_ch1)   ->   dp_c2da_ch1_symbolic

clear
syms ac11 ac12 ac13 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms p1   p2   p3   real

qr_ref1 = [qr11; qr12; qr13; qr14];
q_refi1 = [qi11; qi12; qi13; qi14];
a_ch1   = [ac11; ac12; ac13];
qi2     = [qi21; qi22; qi23; qi24];
p_T     = [p1;   p2;   p3  ];

% q_C1T is treated as the target reference (a_rel1 = 0)
q_C1T = qr_ref1;

dq    = quatdq(a_ch1);
qi1   = quatprod(dq, q_refi1);

qq    = quatprod(q_C1T, quatinv_sym(qi1));
q_C2T = quatprod(qq, qi2);

R_C2T = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);
z     = R_C2T * p_T;

dzda = jacobian(z, a_ch1);
matlabFunction(dzda, ...
    'File', fullfile(cd, 'dp_c2da_ch1_symbolic'), ...
    'Vars', {qr_ref1, a_ch1, q_refi1, qi2, p_T});


%% Section 11 – d(p_cam_ch2)/d(a_ch2)   ->   dp_c2da_ch2_symbolic

clear
syms ac21 ac22 ac23 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms p1   p2   p3   real

qr_ref1 = [qr11; qr12; qr13; qr14];
qi1     = [qi11; qi12; qi13; qi14];
q_ref2  = [qi21; qi22; qi23; qi24];
a_ch2   = [ac21; ac22; ac23];
p_T     = [p1;   p2;   p3  ];

q_C1T = qr_ref1;

qq    = quatprod(q_C1T, quatinv_sym(qi1));

dq    = quatdq(a_ch2);
qi2   = quatprod(dq, q_ref2);

q_C2T = quatprod(qq, qi2);

R_C2T = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);
z     = R_C2T * p_T;

dzda = jacobian(z, a_ch2);
matlabFunction(dzda, ...
    'File', fullfile(cd, 'dp_c2da_ch2_symbolic'), ...
    'Vars', {qr_ref1, qi1, a_ch2, q_ref2, p_T});


%% Section 12 – d(T_ch2)/d(ss_t)   ->   dTdst_ch2_symbolic

clear
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms r1   r2   r3   real

ss_t     = [xt1;  xt2;  xt3;  xt4;  xt5;  xt6 ];
q_C1T    = [qr11; qr12; qr13; qr14];
qi1      = [qi11; qi12; qi13; qi14];
qi2      = [qi21; qi22; qi23; qi24];
r_chaser = [r1;   r2;   r3  ];

R_IL  = lvlh2if(ss_t);

qq    = quatprod(q_C1T, quatinv_sym(qi1));
q_C2T = quatprod(qq, qi2);
R_CI  = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);

T = -R_CI * R_IL * r_chaser;

dTdxt = jacobian(T, ss_t);
matlabFunction(dTdxt, ...
    'File', fullfile(cd, 'dTdst_ch2_symbolic'), ...
    'Vars', {ss_t, q_C1T, qi1, qi2, r_chaser});


%% Section 13 – d([T; a_rel2])/d(a_ch1)   ->   dzdach1_ch2_symbolic

clear
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms qr21 qr22 qr23 qr24 real
syms r1   r2   r3   real
syms a1   a2   a3   real

ss_t     = [xt1;  xt2;  xt3;  xt4;  xt5;  xt6 ];
q_C1T    = [qr11; qr12; qr13; qr14];
q_ref    = [qi11; qi12; qi13; qi14];
qi2      = [qi21; qi22; qi23; qi24];
qr_ref2  = [qr21; qr22; qr23; qr24];
r_chaser = [r1;   r2;   r3  ];
a        = [a1;   a2;   a3  ];

R_IL  = lvlh2if(ss_t);

dq  = quatdq(a);
qi1 = quatprod(dq, q_ref);

qq    = quatprod(q_C1T, quatinv_sym(qi1));
q_C2T = quatprod(qq, qi2);

R_CI = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);
T    = -R_CI * R_IL * r_chaser;

dq2    = quatprod(quatinv_sym(qr_ref2), q_C2T);
a_rel2 = 2 * dq2(2:4) / dq2(1);

z = [T; a_rel2];

dzdach1 = jacobian(z, a);
matlabFunction(dzdach1, ...
    'File', fullfile(cd, 'dzdach1_ch2_symbolic'), ...
    'Vars', {ss_t, q_C1T, a, q_ref, qi2, r_chaser, qr_ref2});


%% Section 14 – d([T; a_rel2])/d(a_ch2)   ->   dzdach2_ch2_symbolic

clear
syms xt1 xt2 xt3 xt4 xt5 xt6 real
syms qr11 qr12 qr13 qr14 real
syms qi11 qi12 qi13 qi14 real
syms qi21 qi22 qi23 qi24 real
syms qr21 qr22 qr23 qr24 real
syms r1   r2   r3   real
syms a1   a2   a3   real

ss_t     = [xt1;  xt2;  xt3;  xt4;  xt5;  xt6 ];
q_C1T    = [qr11; qr12; qr13; qr14];
qi1      = [qi11; qi12; qi13; qi14];
q_ref2   = [qi21; qi22; qi23; qi24];
qr_ref2  = [qr21; qr22; qr23; qr24];
r_chaser = [r1;   r2;   r3  ];
a        = [a1;   a2;   a3  ];

R_IL  = lvlh2if(ss_t);

qq = quatprod(q_C1T, quatinv_sym(qi1));

dq  = quatdq(a);
qi2 = quatprod(dq, q_ref2);

q_C2T = quatprod(qq, qi2);

R_CI = Rot_quat([q_C2T(2); q_C2T(3); q_C2T(4); q_C2T(1)]);
T    = -R_CI * R_IL * r_chaser;

dq2    = quatprod(quatinv_sym(qr_ref2), q_C2T);
a_rel2 = 2 * dq2(2:4) / dq2(1);

z = [T; a_rel2];

dzdach2 = jacobian(z, a);
matlabFunction(dzdach2, ...
    'File', fullfile(cd, 'dzdach2_ch2_symbolic'), ...
    'Vars', {ss_t, q_C1T, qi1, q_ref2, a, r_chaser, qr_ref2});


% =========================================================================
%  LOCAL HELPER FUNCTIONS
% =========================================================================

function q = quatdq(a)
% QUATDQ  Orientation-error quaternion from Gibbs-like vector a.
%   dq(a) = 1/sqrt(4 + ||a||^2) * [2; a]
    q = 1/sqrt(4 + a(1)^2 + a(2)^2 + a(3)^2) * [2; a];
end

function q = quatprod(q1, q2)
% QUATPROD  Hamilton product of two scalar-first quaternions [w;x;y;z].
    w1=q1(1); x1=q1(2); y1=q1(3); z1=q1(4);
    w2=q2(1); x2=q2(2); y2=q2(3); z2=q2(4);
    q = [w1*w2 - x1*x2 - y1*y2 - z1*z2;
         w1*x2 + x1*w2 + y1*z2 - z1*y2;
         w1*y2 - x1*z2 + y1*w2 + z1*x2;
         w1*z2 + x1*y2 - y1*x2 + z1*w2];
end

function qi = quatinv_sym(q)
% QUATINV_SYM  Inverse (= conjugate for unit quaternions) [w;x;y;z].
    qi = [q(1); -q(2); -q(3); -q(4)];
end

function S = skew(v)
% SKEW  3x3 skew-symmetric matrix of a 3-vector.
    S = [ 0,    -v(3),  v(2);
          v(3),  0,    -v(1);
         -v(2),  v(1),  0   ];
end

function R_IL = lvlh2if(ss_t)
% LVLH2IF  Rotation matrix from LVLH frame to inertial frame.
%   ss_t = [r_t; v_t]  (6-element state of the target)
    x_dir = ss_t(1:3) / sqrt(ss_t(1)^2 + ss_t(2)^2 + ss_t(3)^2);
    zz    = cross(ss_t(1:3), ss_t(4:6));
    z_dir = zz / sqrt(zz(1)^2 + zz(2)^2 + zz(3)^2);
    y_dir = cross(z_dir, x_dir);
    R_LI  = [transpose(x_dir); transpose(y_dir); transpose(z_dir)];
    R_IL  = transpose(R_LI);
end

function Q = Rot_quat(q)
% ROT_QUAT  Direction cosine matrix from quaternion (Curtis convention).
%   Source: Curtis, "Orbital Mechanics for Engineering Students"
%
%   q - quaternion [x; y; z; w]  (scalar part LAST)
%   Q - 3x3 direction cosine matrix
q1 = q(1); q2 = q(2); q3 = q(3); q4 = q(4);
Q = [q1^2-q2^2-q3^2+q4^2,  2*(q1*q2+q3*q4),       2*(q1*q3-q2*q4);
     2*(q1*q2-q3*q4),      -q1^2+q2^2-q3^2+q4^2,   2*(q2*q3+q1*q4);
     2*(q1*q3+q2*q4),       2*(q2*q3-q1*q4),       -q1^2-q2^2+q3^2+q4^2];
end
