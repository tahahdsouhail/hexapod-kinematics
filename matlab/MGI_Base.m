function [q_d, T1_E,T2_E, T3_E, err,Ti_before] = MGI_Base(Tb_d, Pa_1, Pa_2, Pa_3, config,delta_in)
%% Ce programme permet de calculer le modèle inverse du centre de la base
% désiré, en calculant le vecteur de variables articulaire q_d des 3
% différentes pattes (le choix des 3 pattes de  l'hexapode (1, 4 et 5) ou
% (2, 3 et 6) ) pour la configuration en stance (3 pattes au contact
% avec le sol) en fonction de la situation désirée de la base Tb_d et
% des positions inchangeable des 3 pattes en contanct avec le sol .
% Tb_d: Matrice 4x4 de transofration homogène de la pose du centre de la
% base dans le repère absolu.
% Pa_1: vecteur de position 3x1 de l'extrémité de la patte 1 ou 2 (config 1
% ou 2 respectivement), dans le repère absolu.
% Pa_2: vecteur de position 3x1 de l'extrémité de la patte 4 ou 3 (config 1
% ou 2 respectivement), dans le repère absolu.
% Pa_3: vecteur de position 3x1 de l'extrémité de la patte 5 ou 6 (config 1
% ou 2 respectivement), dans le repère absolu.
% config: Type de la configuration tripode utilisé pour la marche en stance
%       = 1 : (choix de la configuration avec les pattes 1, 4 et 5
%       respectivement).
%       = 2 : (choix de la configuration avec les pattes 2, 3 et 6
%       respectivement).
% q_d :veteur 1x9 représantant les variables articulaire dans l'ordre q1 q2
% q3 de la patte 1, puis la patte 4 puis 5 pour la configuration 1 ou les
% variables articulaires pour la patte 2, 3 et 6 pour la configuration 2.
% T1_E: Matrice 4x4 de transformation homogène de l'extrémité de la patte 1
% ou 2 (config 1 ou 2 respectivement), dans le repère absolu après mvt.
% T2_E: Matrice 4x4 de transformation homogène de l'extrémité de la patte 4
% ou 3 (config 1 ou 2 respectivement), dans le repère absolu après mvt.
% T3_E: Matrice 4x4 de transformation homogène de l'extrémité de la patte 5
% ou 6 (config 1 ou 2 respectivement), dans le repère absolu après mvt.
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
%             .rot : vecteur 1x3 des écart angulaire (en °) entre les 
%               matrices de rotations du centre de la base à partir des 
%               différentes pattes.
%             .Err_PBE : vecteur 1x3 où chaque élement i du vecteur 
%               représente la plus grande erreur absolue entre la position
%               de la patte i dans le repère de la base désirée et la
%               position de cette même patte via MGD de la patte à partir
%               des variable articulaires calculées.
%             .posD : vecteur 1x3 des erreurs absolues entre la position du
%               centre de la base désirée et celle calculée à partir du
%               vecteur des variables articualires extraite du
%               MGI.
%             .rotD: vecteur 1x3 de l'écart entre la matrice de rotation du
%               cetenre de la base désirée et celle calculée à partir du
%               vecteur des variables articulaires extraite du MGI.
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tol = 1e-12; % valeur de tolérance empirique

% Initialisation de la configuration des pattes et distances de contraintes
if(length(config) == 1)
    switch config
        case 1
            num = [1 4 5];
        case 2
            num = [2 3 6];
        otherwise
            fprintf('Config est un nombre soit 1 (pour les pattes 1,4,5) ou 2 (pour les pattes 2,3,6)!');
            return;
    end
else
    fprintf('Config est un nombre soit 1 (pour les pattes 1,4,5) ou 2 (pour les pattes 2,3,6)!');
    return;
end

% PAssage de la posotion des pattes du repère absolu vers le repère de la
% base en mouvement (pose de la base désirée).
% Tb{i}: Les matrices de transofrmations homogènes des situations des
% pattes dans le repère désiré de la base.
Pb{1} = Tb_d \ [Pa_1 ; 1] ;
Tb{1} = transl(Pb{1}(1:3));
Pb{2} = Tb_d \ [Pa_2 ; 1] ;
Tb{2} = transl(Pb{2}(1:3));
Pb{3} = Tb_d \ [Pa_3 ; 1] ;
Tb{3} = transl(Pb{3}(1:3));

Err_PB_E = cell(1,3);
Tb_E = cell(1,3);
Pb_E = cell(1,3);
Ta_E = cell(1,3);
Q_ = cell(1,3); Q = cell(1,3); 
for i=1:3
    Q{i} =  MGI_Base_vers_Patte(Tb{i}, num(i), 3);
    if(mod(num(i),2)==1)
        Q_{i} = Q{i}(1,:);
    else
        Q_{i} = Q{i}(2,:);
    end
    Tb_E{i} = Model_Direct_Patte(Q_{i} , num(i));
    Pb_E{i} = Tb_E{i}(:,4);
    Err_PB_E{i} = max(abs(Pb_E{i} - Pb{i})) ;
    Ta_E{i} = Tb_d*Tb_E{i}; % Si il y a une merde c'est la (à revérifier)...
end

Ti_before = cell(1,3); % préparation de liste de 3 TH des pattes.
q = [Q_{1} Q_{2} Q_{3}];

% Test de la solution via MGD en augmentant la tolérance :
tolerence.rig = 1e-2; % Tolérance sur la rigidité de 1 cm au début.
tolerence.pos = 1e-2; % Tolérance sur la pos au centre de la base  de 1 cm au début.
tolerence.theta = 3; % Tolérance sur les ecarts type de 3° au début
[T_base, err] = MGD_Base(q, Ta_E{1}, Ta_E{2}, Ta_E{3}, config,tolerence);
err.Err_PBE = [Err_PB_E{1} Err_PB_E{2} Err_PB_E{3}];

% Si l'erreur de rigidité est supérieur à 1mm ou l'erreur sur la position
% du centre de la base est supérieure à 1mm alors:
% Optimisiation paramétrique :

if (max(err.rigide)> 1e-3) ||(max(err.pos) > 1e-3)
    % Les detla représentent la rotation de rotule a doigt au tour de l'axe y
    % effecteur et x effecteur de la patte (ces angles ne sont pas actionnés et
    % sont une résultant des contraintes trop importantes).
    if nargin <6 || isempty(delta_in)
        delta_initial = zeros(1, 6);
    else
        delta_initial =delta_in;
    end
    xmin = -0.001;
    xmax= 0.001;
    l3 = 0.1148;% distance entre l'articulation 3 et l'extrémité de la patte
    % les variations dangles minimales et max pour chaque rotations:
    lb = [asin(xmin/l3), asin(xmin/l3), asin(xmin/l3),asin(xmin/l3), asin(xmin/l3), asin(xmin/l3)];  % Lower bounds
    ub = [asin(xmax/l3), asin(xmax/l3), asin(xmax/l3),asin(xmax/l3), asin(xmax/l3), asin(xmax/l3)];     % Upper bounds
    k = 0;
    while (max(err.rigide)> 1e-3) ||(max(err.pos) > 1e-3)
        k = k +1;
        options = optimoptions('fmincon','Display', 'iter', 'TolX', 1e-5, 'TolFun', 1e-6);
        if(max(err.pos) >1e-3 )
            [delta_opt, e_val, exitflag] = fmincon(@(delta) fonction_Objectif(delta, Ta_E{1}, Ta_E{2}, Ta_E{3},q,...
                @MGD_Base,1),delta_initial,[],[],[], [], lb, ub, [],  options);
        elseif(max(err.rigide) >1e-3  && max(err.pos) <1e-3 )
            [delta_opt, e_val, exitflag] = fmincon(@(delta) fonction_Objectif(delta, Ta_E{1}, Ta_E{2}, Ta_E{3},q,...
                @MGD_Base,2),delta_initial,[],[],[], [], lb, ub, [],  options);
        end

        Ta_Edetla{1} =Ta_E{1}* troty(delta_opt(1))*trotx(delta_opt(2));
        Ta_Edetla{2} =Ta_E{2}* troty(delta_opt(3))*trotx(delta_opt(4));
        Ta_Edetla{3} =Ta_E{3}* troty(delta_opt(5))*trotx(delta_opt(6));
        [T_base, err] = MGD_Base(q, Ta_Edetla{1}, Ta_Edetla{2}, Ta_Edetla{3}, config,tolerence);
        
        if(k > 50)
            options = optimoptions('gamultiobj', 'Display', 'iter', 'PopulationSize', 100,'ParetoFraction', 0.35, 'MaxGenerations', 50);
            nvars = 6;
            [delta_opt, e_val, exitflag] = gamultiobj(@(delta) multi_objective_function(delta, Ta_E{1}, Ta_E{2}, Ta_E{3},q, @MGD_Base), ...
                    nvars, [], [], [], [], lb, ub, options);
            Ta_Edetla{1} =Ta_E{1}* troty(delta_opt(1))*trotx(delta_opt(2));
            Ta_Edetla{2} =Ta_E{2}* troty(delta_opt(3))*trotx(delta_opt(4));
            Ta_Edetla{3} =Ta_E{3}* troty(delta_opt(5))*trotx(delta_opt(6));
            [T_base, err] = MGD_Base(q, Ta_Edetla{1}, Ta_Edetla{2}, Ta_Edetla{3}, config,tolerence);
        end
        delta_initial = delta_opt;
    end
    err.Err_PBE = [Err_PB_E{1} Err_PB_E{2} Err_PB_E{3}];
    err.Delta = delta_opt;
    
    for i = 1:3
        Ti_before{i} = Ta_E{i};
    end
    T1_E = Ta_Edetla{1}; % Matrice de TH de la pose de la patte (1 ou 2) après mvt + delta rotule
    T2_E = Ta_Edetla{2}; % Matrice de TH de la pose de la patte (3 ou 4) après mvt + delta rotule
    T3_E = Ta_Edetla{3}; % Matrice de TH de la pose de la patte (1 ou 2) après mvt + delta rotule
else
    err.Delta =[];
    for i = 1:3
        Ti_before{i} = Ta_E{i};
    end
    T1_E = Ta_E{1}; % Matrice de TH de la pose de la patte (1 ou 2) après mvt
    T2_E = Ta_E{2}; % Matrice de TH de la pose de la patte (3 ou 4) après mvt
    T3_E = Ta_E{3}; % Matrice de TH de la pose de la patte (1 ou 2) après mvt
end

err.posD = abs(Tb_d(1:3,4) - T_base(1:3,4))'; 

%% Cohérance entre les 2 matrices de rotation (desirée et calculé avec les q):
% Calcul des écarts entre les rotations :
% Passage de matrice de rotation à quaternions

%Quat{1} = quaternion( T_base(1:3,1:3),'rotmat','frame');
Quat{1} = quaternion( T_base(1:3,1:3),'rotmat','point');
%Quat{2} = quaternion( Tb_d(1:3,1:3),'rotmat','frame');
Quat{2} = quaternion( Tb_d(1:3,1:3),'rotmat','point');
assert(abs(norm(Quat{1})-1)<tol && abs(norm(Quat{2})-1)<tol ,'Quaternion non unitaires !');
% Ecart angulaire:
err.rotD = rad2deg(dist(Quat{1},Quat{2})); %Ecart angulaire en degrée


q_d = q;    % vecteur désiré calculé.




    function erreur = fonction_Objectif(delta, T1_initial, T2_initial, T3_initial,q, MGD_Base, x)

        % Appliquer les rotations aux matrices initiales
        T1_new = T1_initial * troty(delta(1))*trotx(delta(2));  % Rotation autour de Y puis Z pour T1
        T2_new = T2_initial * troty(delta(3))*trotx(delta(4));  % Rotation autour de Y pour T2
        T3_new = T3_initial * troty(delta(5))*trotx(delta(6));  % Rotation autour de Y pour T3

        % Calculer l'erreur avec les nouvelles matrices
        [T_test, err_t] = MGD_Base(q,T1_new, T2_new, T3_new,config,tolerence);
        if x ==1
            erreur = 1*max(abs(err_t.pos)); %+ 0.1*max(abs(err.rigide));
        else
            erreur = 1*max(abs(err_t.rigide));
        end
    end

    function [erreur1, erreur2] = multi_objective_function(delta, T1_initial, T2_initial, T3_initial,q, MGD_Base)

        % Appliquer les rotations aux matrices initiales
        T1_new = T1_initial * troty(delta(1))*trotx(delta(2));  % Rotation autour de Y puis Zpour T1
        T2_new = T2_initial * troty(delta(3))*trotx(delta(4));  % Rotation autour de Y pour T2
        T3_new = T3_initial * troty(delta(5))*trotx(delta(6));  % Rotation autour de Y pour T3

        % Calculer l'erreur avec les nouvelles matrices
        [T_base_, err_] = MGD_Base(q,T1_new, T2_new, T3_new,config,tolerence);
        erreur1 = max(abs(err_.pos));
        erreur2 = max(abs(err_.rigide));
    end




end