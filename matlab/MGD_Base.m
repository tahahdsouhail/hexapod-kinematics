function [T_base, err, msg_error] = MGD_Base(q, T1, T2, T3, config, tolerence, parametres)
%% Ce programme permet de calculer le modèle direct de la base en fonction
% des variables articulaires de 3 pattes, ainsi que la pose  de l'extrémité
% de chaque patte dans le repère absolu, et le choix des 3 pattes de
% l'hexapode (1, 4 et 5) ou (2, 3 et 6).
% q : veteur 1x9 représantant les variables articulaire dans l'ordre q1 q2
% q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou les
% variables articulaires pour la patte 2, 3 et 6 pour la configuration 2.
% T1: Matrice 4x4 de transformation homogène de l'extrémité de la patte 1
% ou 2 (config 1 ou 2 respectivement), dans le repère absolu.
% T2: Matrice 4x4 de transformation homogène de l'extrémité de la patte 4
% ou 3 (config 1 ou 2 respectivement), dans le repère absolu.
% T3: Matrice 4x4 de transformation homogène de l'extrémité de la patte 5
% ou 6 (config 1 ou 2 respectivement), dans le repère absolu.
% config: Type de la configuration tripode utilisé pour la marche en stance
%       = 1 : (choix de la configuration avec les pattes 1, 4 et 5
%       respectivement).
%       = 2 : (choix de la configuration avec les pattes 2, 3 et 6
%       respectivement).
% tolerence : structure contenant les tolérances du robot, 
%           .rig : tolérence de rigidité de la structure.
%           .pos : tolérence sur l'erreur position du centre de la base
%           pour les 3 pattes.
%           .theta: tolérance sur l'écart type entre les différentes
%           matrices de rotations au centre de la base à partir de 3
%           pattes.
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.
% T_base : Matrice de transofrmation de la pose du centre de la base dans
% le repère absolu.
% err: structure contenant les différentes erreurs absolus durant les
% différents calculs:
%             .rigide : vecteur 1x3 contenant les erreurs absolus des
%               contrainte de rigidité de la plateforme entre :
%               les distances d_ij et les distances des posistions des
%               points d'encrage calculé, par exemple pour config=1 la
%               distance | d23 - || O_2 - O_3 ||  |.
%             .pos : vecteur 1x3 contenant la distance entre les 3 points
%               du centre de la base calculé réspectivement à partir de la
%               patte en stance (C^A_i), ainsi pour la config =1 le premier
%               élement représente la distance entre C^A_1 et C^A_4.
%             .Entre_moy_et_modele: vecteur 1x3 contenant les erreurs
%               entre la position du centre de la base calculé en moyennant
%               les 3 centres à partir des pattes (t1 + t2 + t3)/3  et la 
%               position calculée à partir du modèle du triangle isocèle 
%               Pc  = (2*P_4 + P1+P5)/4.
%               .rot : vecteur 1x3 des écart angulaire entre les matrices
%               de rotations du centre de la base à partir des différentes
%               pattes.
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%
tol = 1e-12; % valeur de tolérance empirique
% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;
LeH = @(u) ((-1)^u -2*u+7)/4;
%Les paramêtres du robot en (m)%

if nargin < 7
    body_length = 0.19;
    body_width = 0.15;
    l1 = 0.055635; l2 = 0.07; l3 = 0.1148;
    r1 = 0.0047; r2 = 0.0051;
    d3 = 0.006;
    if nargin == 6
        tol_rig = tolerence.rig;
        tol_pos = tolerence.pos;
        tol_theta = tolerence.theta;
    else
        tol_rig = 2e-3; % tolérance de 2mm sur la rigidité de la plateforme
        tol_pos = 1e-3; % tolérance de 1mm sur position finale entre les 3 points
        tol_theta = 2; % tolérance de 2° sur orientation finale entre les 3 points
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
    tol_rig = parametres.tol_rig; 
    tol_pos = parametres.tol_pos; 
    tol_theta = parametres.tol_theta; 
end
d1 = body_length/2; d2 = body_width/2; 

% Initialisation de la configuration des pattes et distances de contraintes
if(length(config) == 1)
    switch config
        case 1
            num = [1 4 5];
            d_ij(1) = sqrt((2*d2)^2+d1^2); %distance entre le point d'encrage B2 et B3
            d_ij(2) = d_ij(1); %distance entre le point d'encrage B3 et B6
            d_ij(3) = 2*d1; %distance entre le point d'encrage B6 et B2
        case 2
            num = [2 3 6];
            d_ij(1) = sqrt((2*d2)^2+d1^2); %distance entre le point d'encrage B1 et B4
            d_ij(2) = d_ij(1); %distance entre le point d'encrage B4 et B5
            d_ij(3) = 2*d1; %distance entre le point d'encrage B5 et B1
        otherwise
            fprintf('Config est un nombre soit 1 (pour les pattes 1,4,5) ou 2 (pour les pattes 2,3,6)!');
            return;
    end
else
    fprintf('Config est un nombre soit 1 (pour les pattes 1,4,5) ou 2 (pour les pattes 2,3,6)!');
    return;
end

%% ------------------------------------------------
% Modele Géométrique pour chaque patte vers le point d'encrage qui correspend:
T ={zeros(4,4), zeros(4,4),zeros(4,4)};
T_pattes = {T1, T2, T3};
Tb = T; Tf= Tb;
for i = 1:3
    q1 = q(1+3*(i-1));    q2 = q(2+3*(i-1));    q3 = q(3+3*(i-1));
    lambda = LeLambda(num(i));
    T{i}(1,1) = -lambda*sin(q1);
    T{i}(1,2) = lambda*cos(q1);
    T{i}(1,3) = 0;
    T{i}(1,4) = -r2-2*d2*lambda*sin(q1);

    T{i}(2,1) = -lambda*cos(q1)*cos(q2+q3);
    T{i}(2,2) = -lambda*sin(q1)*cos(q2+q3);
    T{i}(2,3) = sin(q2+q3);
    T{i}(2,4) = -r1*sin(q2+q3)-lambda*cos(q2+q3)*l1-lambda*cos(q3)*l2-lambda*2*d2*cos(q1)*cos(q2+q3)-lambda*l3;

    T{i}(3,1) = lambda*cos(q1)*sin(q2+q3);
    T{i}(3,2) = lambda*sin(q1)*sin(q2+q3);
    T{i}(3,3) = cos(q2+q3);
    %erreuuuuuuuuuuur
    %T{i}(3,4) = lambda*(-r1*cos(q2+q3)+l1*sin(q2+q3)+l2*sin(q3)+2*d2*cos(q1)*sin(q2+q3));
    T{i}(3,4) = -r1*cos(q2+q3)+lambda*(l1*sin(q2+q3)+l2*sin(q3)+2*d2*cos(q1)*sin(q2+q3));

    T{i}(4,1) = 0;
    T{i}(4,2) = 0;
    T{i}(4,3) = 0;
    T{i}(4,4) = 1;

    T{i} = T_pattes{i} * T{i};
    Tb{i} = [0 LeLambda(num(i) - LeLambda(num(i))) 0 -d2;
        -LeLambda(num(i) - LeLambda(num(i))) 0 0 LeLambda(num(i) - LeLambda(num(i)))*LeH(num(i) - LeLambda(num(i)))*d1;
        0 0 1 -d3;
        0 0 0 1]; % Passage entre le point d'encrage et le centre de la base
    Tf{i} = T{i}*Tb{i}; % Passaage de la patte{i} au centre de la base
    P_f{i} = Tf{i}(:,4); % Posistion du centre de la base à partir de la patte{i}
    R_f{i} = Tf{i}(1:3,1:3); % Rotation du centre de la base à partir de la patte{i}
end
%% Calcul des contraintes de rigidité de la plateforme :
err_tol(1) = abs(norm(T{1}(1:3,4) - T{2}(1:3,4)) -d_ij(1) );
err_tol(2) = abs(norm(T{2}(1:3,4) - T{3}(1:3,4)) -d_ij(2) );
err_tol(3) = abs(norm(T{3}(1:3,4) - T{1}(1:3,4)) -d_ij(3) );


err.rigide = err_tol;
if(max(err_tol) > tol_rig)
    msg_error = 'Contraintes de rigidités non respectées';
    fprintf('Contraintes de rigidités non respectées\n');
    warning('les variables articulaire ne permettent pas d"atteindre une pose désirée ');
    return;
end

%% Calcul de la situation de la Base :
err_tol(1) = norm(P_f{1} - P_f{2});
err_tol(2) = norm(P_f{2} - P_f{3});
err_tol(3) = norm(P_f{3} - P_f{1});
err.pos = err_tol; % Erreur de position

% Vérification des erreurs entre les positions finale de la base à partir
% des différentes pattes dans l'ordre de tolérance.
if(max(err_tol) > tol_pos)
    msg_error = 'Position de la base à partir des pattes non conforme';
    fprintf('Position de la base à partir des pattes non conforme\n');
    warning('Erreur sur la position de la base trop importante');
    return;
end
%% Position de la base moyennée.
P_base   = (P_f{1}(1:3) + P_f{2}(1:3) + P_f{3}(1:3)) / 3;
P_base_c = ((2*T{2}(1:3,4) + T{1}(1:3,4) + T{3}(1:3,4))/4) - [0;0;d3]; 
if(max(abs(P_base - P_base_c)) < tol_pos*0.1)
    fprintf('Position presque similaire à la moyenne\n');   
else
    fprintf('Position PAS similaire à la moyenne\n');
end
err.Entre_moy_et_modele = abs(P_base - P_base_c)' ;
%% Position de la rotation moyennée.
% Cohérance individuelle des matrices de rotations:
for i=1:3
    if((max((abs(R_f{i}*R_f{i}'-eye(3,3))),[],'all') > tol )|| (abs(det(R_f{i})-1)>tol)  )
        msg_error = 'Matrice de rotation incohérente individuellement';
        fprintf('Matrice %d incohérente'\n',i);
        warning('Matrice incohérente !!');
        return;
    end
end
%% Cohérance entre les matrices de rotation:
% Calcul des écarts entre les rotations :
% Passage de matrice de rotation à quaternions
for i=1:3
    %Quat{i} = quaternion( R_f{i},'rotmat','frame');
    Quat{i} = quaternion( R_f{i},'rotmat','point');
end
assert(abs(norm(Quat{1}) -1)<tol && abs(norm(Quat{2}) -1)<tol && abs(norm(Quat{3}) -1)<tol,'Quaternion non unitaires !');
% Ecarts angulaire:
theta(1) = rad2deg(dist(Quat{1},Quat{2}));
theta(2) = rad2deg(dist(Quat{2},Quat{3}));
theta(3) = rad2deg(dist(Quat{3},Quat{1}));

err.rot = theta; %Ecart angulaire en degrée

if(max(abs(theta))> tol_theta)
    msg_error = 'Ecart angulaire entre rotations trop grand';
    fprintf('Ecart angulaire entre rotations trop grand'\n');
    warning('Ecart angulaire de la base trop important');
    return;
end
q_mean = normalize(Quat{1} + Quat{2}+ Quat{3});
R_base= quat2rotm(q_mean);

T_base = [[R_base P_base]; [0 0 0 1]];
msg_error = 'Calcul réussi !!';
end