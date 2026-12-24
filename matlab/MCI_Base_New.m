function [dq_k, Jinv, err, A] = MCI_Base_New(q, dX_d, T1, T2, T3, config, a_R_b0,  parametres)
%% Ce programme permet de calculer le modèle cinémariquez inverse du 
% centre de la base désiré, en calculant le vecteur de vitesses 
% articulaire dq_d des 3 différentes pattes (le choix des 3 pattes de 
% l'hexapode (1, 4 et 5) ou  (2, 3 et 6) ) pour la configuration en stance
% (3 pattes au contact  avec le sol) en fonction du torseur cinématique 
% désirée de la base dX_d (vitesse + vitesse de rotation) et des variables 
% articulaire,  ainsi que la matrice de rotation de l'extrémité de chaque 
% patte dans le repère absolu, et le choix du tripode  de l'hexapode 
% (1, 4 et 5) ou (2, 3 et 6).
% q : veteur 1x9 représantant les variables articulaire dans l'ordre q1 q2
% q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou les
% variables articulaires pour la patte 2, 3 et 6 pour la configuration 2.
% dX_d =  vecteur (6x1) des viteses du centre de la base Vx, Vy Vz
% et vitesse de rotation de ce dernier Wx, Wy, Wz désiré dans le repère B0.
% T1: Matrice 4x4 de TH de l'extrémité de la patte 1
% ou 2 (config 1 ou 2 respectivement), dans le repère absolu.
% T2: Matrice 4x4 de TH de l'extrémité de la patte 4
% ou 3 (config 1 ou 2 respectivement), dans le repère absolu.
% T3: Matrice 3x3 de TH de l'extrémité de la patte 5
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
% dq_k : veteur 1x9 représantant les vitesses articulaire dans l'ordre q1 
% q2 q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou 
% les variables articulaires pour la patte 2, 3 et 6 pour la config 2.
% Jinv = retourne 3 matrices 3x3 représentant la jacobienne inverse de 
% position de la  patte vers le point d'encrage des 3 pattes de la 
% configuration dans le repère de la patte concernée.
% A_ : retourne la matrice de passage des points
% d'encrages vers la base
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%
% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;

M =[1 4 5
    2 3 6]; % matrice des configurations
%Les paramêtres du robot en (m)%
tol = 1e-12; % valeur de tolérance empirique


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
if nargin < 8
    [dX, Jp, A_plus, A, b0_R_b] = MCD_Base_New(q, zeros(1,9), T1, T2, T3, k, a_R_b0);
else
    [dX, Jp, A_plus, A, b0_R_b] = MCD_Base_New(q, zeros(1,9), T1, T2, T3, k, a_R_b0,parametres);
end
Jinv = cell(3,1);
dQ = cell(3,1);
err = cell(3,1);
for j =1 : 3
    Jinv{j} = inv(Jp{j});
    dQ{j} =-Jinv{j}*b0_R_b'*A{j}*dX_d;
end
dq_k = [dQ{1}' dQ{2}' dQ{3}'];

end