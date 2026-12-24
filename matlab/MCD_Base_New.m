function [dX, Jp, A_plus, A, b0_R_b] = MCD_Base_New(q, dq, T1, T2, T3, config, a_R_b0,  parametres)
%% Ce programme permet de calculer le modèle cinématique direct de la base
% en fonction des variables articulaires de 3 pattes, des variations de 
% ces variable en fonction du temps , ainsi que la matrice de rotation de 
% l'extrémité de chaque patte dans le repère absolu, et le choix du tripode
% de l'hexapode (1, 4 et 5) ou (2, 3 et 6).
% q : veteur 1x9 représantant les variables articulaire dans l'ordre q1 q2
% q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou les
% variables articulaires pour la patte 2, 3 et 6 pour la configuration 2.
% dq : veteur 1x9 représantant les vitesses articulaire dans l'ordre q1 q2
% q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou les
% variables articulaires pour la patte 2, 3 et 6 pour la configuration 2
% T1: Matrice 4x4 de TH de l'extrémité de la patte 1
% ou 2 (config 1 ou 2 respectivement), dans le repère absolu.
% T2: Matrice 4x4 de TH de l'extrémité  de la patte 4
% ou 3 (config 1 ou 2 respectivement), dans le repère absolu.
% T3: Matrice 3x3 de TH de  l'extrémité de la patte 5
% ou 6 (config 1 ou 2 respectivement), dans le repère absolu.
% config: Type de la configuration tripode utilisé pour la marche en stance
%       = 1 : (choix de la configuration avec les pattes 1, 4 et 5
%       respectivement).
%       = 2 : (choix de la configuration avec les pattes 2, 3 et 6
%       respectivement).
% a_R_b0 : matrice de rotation 3x3 du repère absolu vers le repère inital
% de la base.
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.
% dX = retourne un vecteur (6x1) des viteses du centre de la base Vx, Vy Vz
% et vitesse de rotation de ce dernier Wx, Wy, Wz dans le repère B0.
% Jp = retourne 3 matrices 3x3 représentant la jacobienne de position de la
% patte vers le point d'encrage des 3 pattes de la configuration dans le 
% repère de la patte concernée.
% A_plus : retourne la matrice de pseudo-inverse de passage des points
% d'encrages vers la base
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%


% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;
LeH = @(u) ((-1)^u -2*u+7)/4;
M =[1 4 5
    2 3 6]; % matrice des configurations
%Les paramêtres du robot en (m)%

if nargin < 8
    body_length = 0.19;
    body_width = 0.15;
    l1 = 0.055635; l2 = 0.07; l3 = 0.1148;
    r1 = 0.0047; r2 = 0.0051;
    d3 = 0.006;
    if nargin < 7
        a_R_b0 = eye(3);
    end
else
    body_length = parametres.length;
    body_width = parametres.width;
    l1 = parametres.L1;
    l2 = parametres.L2;
    l3 = parametres.L3;
    r1 = parametres.R1;
    r2 = parametres.R2;
    d3 = parametres.D3;
    
end
d1 = body_length/2; d2 = body_width/2;

k = config ; % numéro de la config

[T_base, err] = MGD_Base(q, T1, T2, T3, k);
A_R_b =   T_base(1:3,1:3);
b0_R_b = a_R_b0' * A_R_b;
Jp = cell(3,1);
A = cell(3,1);
b_P_E = cell(3,1);

for j=1:3
    q1 = q((j-1)*3 +1);
    q2 = q((j-1)*3 +2);
    q3 = q((j-1)*3 +3);
    n_patte = M(k,j);
    b_T_E = Model_Direct_Patte([q1 q2 q3] , n_patte);
    b_P_E{j} = b_T_E(1:3,4);
    b0_P_E= b0_R_b*b_P_E{j};
    A{j} = [eye(3), -skew(b0_P_E)];
    [dX, Jac] = MCD_Patte([q1 q2 q3], [0 0 0],n_patte);
    Jp{j} = Jac(1:3,1:3);
end
A_ = [A{1}; A{2}; A{3}];
A_Det= det(A_'*A_);
A_plus = pinv(A_);

J = [b0_R_b*Jp{1},zeros(3),zeros(3);
          zeros(3), b0_R_b*Jp{2}, zeros(3);
          zeros(3),zeros(3), b0_R_b*Jp{3}];

dX = -A_plus * J* dq';
end
