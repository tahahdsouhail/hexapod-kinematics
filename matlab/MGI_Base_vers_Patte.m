function [Q, Err] = MGI_Base_vers_Patte(T , n, methode, parametres)
%% Ce programme permet de calculer le modèle inverse d'une patte
% n = numéro de la patte de 1 à 6
% T = matrice de transofrmation homogène 4x4 du MGD de la base à
% l'effecteur
% methode = le type de methode,
%           = 1 ==> calcul de q1, q23 à partir de la matrice de rotation
%           ensuite q2 à partir de Pxd et Pzd. (1 configuration retournée)
%           = 2 ==> calcul de q1 à partir de la matrice de rotation ensuite
%           utilisation de Pxd et Pzd (eq type 8) pour calculer q2 et q3.
%           (2 configuration retournées)
%           = 3 ==> calcul de q1, q2, q3 à partir de Pxd, Pyd et Pzd (4
%           configuration retournées).
%           = 0 ==> par defaut 0 (il utilisera toutes les methodes dans 
%           l'ordre 1, ensuite 2 ensuite 3 tant que l'erreur de Pz est 
%           importante.
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.
% Q = retourne une matrice k x 3 où k représente le nombre de configurations
% possibles (1, 2, 4) et les 3 colonnes représentente les variables
% articulaires [q1 q2 q3]
% Err = Erreur sur Pz de la ou les solutions Q. 
if nargin < 3
    methode = 0; % valeur par defaut de methode
end
compteur = 0; % un compteur de solutions
tol = 1e-12; % valeur de tolérance empirique
Sx_d = T(1,1); Sy_d = T(2,1); Sz_d = T(3,1);
Nx_d = T(1,2); Ny_d = T(2,2); Nz_d = T(3,2);
Ax_d = T(1,3); Ay_d = T(2,3); Az_d = T(3,3);
Px_d = T(1,4); Py_d = T(2,4); Pz_d = T(3,4);

% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;
LeH = @(u) ((-1)^u -2*u+7)/4;

%Les paramêtres du robot en (m)%
if nargin < 4
    body_length = 0.19;
    body_width = 0.15;
    l1 = 0.055635; l2 = 0.07; l3 = 0.1148;
    r1 = 0.0047; r2 = 0.0051; d3 = 0.006;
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
%% ------------------------------------------------
% Calcul de q1 :
if((abs(Sx_d) >= tol) || (abs(Sy_d) >= tol))
    q1 = atan2(Sy_d, Sx_d);
elseif ((abs(Az_d) >= tol) && ((abs(Nx_d) >= tol) || (abs(Ny_d) >= tol)))
    q1 = atan2(-Nx_d/Az_d, Ny_d/Az_d);
elseif ((abs(Nz_d) >= tol) && ((abs(Ax_d) >= tol) || (abs(Ay_d) >= tol)))
    q1 = atan2(Ax_d/Nz_d, -Ay_d/Nz_d);
else
    fprintf('Singularité sur q1\n');
    q1 = NaN;
    %error('Calcul impossible, singularité sur q1');
    warning('Calcul impossible, singularité sur q1');
end
%% -----------------------------------------
% Clacul de q23 :
if((abs(Nz_d) >= tol) || (abs(Az_d) >= tol))
    q23 = atan2(Nz_d, Az_d);
else
    if (any(isnan(q1)))
        fprintf('Singularité sur q23\n');
        q23 =NaN;
        warning('Calcul impossible, singularité sur q23');
    elseif ((abs(Ax_d) >= tol) || (abs(Ny_d) >= tol))
        q23 = atan2(Ax_d/sin(q1), Ny_d/cos(q1));
    elseif ((abs(Ay_d) >= tol) || (abs(Nx_d) >= tol))
        q23 = atan2(-Nx_d/cos(q1), -Ay_d/sin(q1));
    else
        fprintf('Singularité sur q23\n');
        q23 =NaN;
        warning('Calcul impossible, singularité sur q23');
    end
end

%% ---------------------------------------------------------------
% Choix de la méthodes :
switch methode
    case 0
        %%-------------------------------------------------------------
        % Calcul de q2 et q3:
        %% --------------------------------------------------------------
        % Méthode 1 :
        Test_q2 = Calc_q2_PxPy(q1,q23);
        if(any(isnan(Test_q2.erreur)))
            fprintf('Utilisation d"autres métodes !!\n');
        elseif (Test_q2.erreur < tol)
            q2 = Test_q2.val;
            Err = Test_q2.erreur;
            q3 = q23 - q2; % Calcul de q3 pour ce cas
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une configuration retournée !!\n');
            return; % retour de la fonction MGI_Patte
        else
            fprintf('Erreur trop grande, utilisation d"autres métodes !!\n');
            compteur = 1;
            Q_all(compteur,:) = [q1,Test_q2.val,q23-Test_q2.val];
            Err_All(compteur) =  Test_q2.erreur;
        end
        %% -----------------------------------------------------------------
        % Méthode 2 :
        [Test2, Test2_q3] = Calc_q3_type8(q1, q23);
        if(any(isnan(Test2.erreur)))
            fprintf('Utilisation d"autres métodes !!\n');
        elseif ((Test2.erreur(1) < tol) && (Test2.erreur(2) >= tol) )
            q2 = Test2.val(1);
            q3 = Test2_q3(1);
            Err = Test2.erreur(1);
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une seule configuration retournée !!\n');
            return;
        elseif ((Test2.erreur(2) < tol) && (Test2.erreur(1) >= tol) )
            q2 = Test2.val(2);
            q3 = Test2_q3(2);
            Err = Test2.erreur(2);
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une seule configuration retournée !!\n');
            return;
        elseif ((Test2.erreur(1) < tol) && (Test2.erreur(2) < tol) )
            q2(1) = Test2.val(1);
            q2(2) = Test2.val(2);
            q3(1) = Test2_q3(1); q3(2) = Test2_q3(2);
            Err(1) = Test2.erreur(1);Err(2) = Test2.erreur(2);
            Q = [q1 q2(1) q3(1);q1 q2(2) q3(2)]; % Création de la matrice 2 x 3 de retour
            fprintf('Calcul des deux solutions de q2 et q3 réussi !!\n');
            fprintf('Deux configurations retournées !!\n');
            return;
        else
            fprintf('Erreur trop grande, utilisation d"autres métodes !!\n');
            compteur = compteur +1;
            Q_all(compteur,:) = [q1,Test2.val(1),Test2_q3(1)];
            Err_All(compteur) =  Test2.erreur(1);

            compteur = compteur +1;
            Q_all(compteur,:) = [q1,Test2.val(2),Test2_q3(1)];
            Err_All(compteur) =  Test2.erreur(2);
        end
        %% ----------------------------------------------------------
        % Nouvelle Méthode 3 :
        [Test3_q1, Test3_q2, Test3_q3] = Calc_Q_P();
        if(any(isnan(Test3_q2.erreur)))
            fprintf('Utilisation d"autres métodes !!\n');
        else
            mask = (Test3_q2.erreur < tol);
            positions = find(mask);
            if(~isempty(positions))
                for i=1: length(positions)
                    Q(i,1:3) = [Test3_q1.val(positions(i)) Test3_q2.val(positions(i)) Test3_q3.val(positions(i))];
                    Err(i) = Test3_q2.erreur(positions(i));
                end
                fprintf('Calcul des solutions de Q réussi !!\n');
                fprintf('Configurations retournées !!\n');
                return;
            else
                fprintf('Erreur trop grande, utilisation d"autres métodes !!\n');
                compteur = compteur +1;
                for i = 1: length(Test3_q2.val)
                    Q_all(compteur,:) = [Test3_q1.val(i),Test3_q2.val(i),Test3_q3.val(i)];
                    Err_All(compteur) =  Test3_q2.erreur(i);
                    compteur = compteur +1;
                end
            end
        end
        %%-------------------------------------------------------------
        fprintf('Utilisation de toutes les méthodes sans trouvé une erreur nulle sur Pz !!\n');
        fprintf('Retour de toutes les configurations calculés et leur erreurs !!\n');
        fprintf('Pour les différentes méthodes: !!\n');
        Q = Q_all;
        Err =  Err_All;
        return;
    case 1
        %% --------------------------------------------------------------
        % Méthode 1 :
        Test_q2 = Calc_q2_PxPy(q1,q23);
        if(any(isnan(Test_q2.erreur)))
            fprintf('Singularités !! utiliser une autre méthode !!\n');
            return;
        elseif (Test_q2.erreur < tol)
            q2 = Test_q2.val;
            Err = Test_q2.erreur;
            q3 = q23 - q2; % Calcul de q3 pour ce cas
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une configuration retournée !!\n');
            return; % retour de la fonction MGI_Patte
        else
            fprintf('Erreur trop grande, configuraturation retournée, mais autres méthodes préconisé !!\n');
            Q = [q1,Test_q2.val,q23-Test_q2.val];
            Err = Test_q2.erreur;
            return; % retour de la fonction MGI_Patte
        end
    case 2
         %% -----------------------------------------------------------------
        % Méthode 2 :
        [Test2, Test2_q3] = Calc_q3_type8(q1, q23);
        if(any(isnan(Test2.erreur)))
            fprintf('Singularités !! utiliser une autre méthode !!\n');
            return;
        elseif ((Test2.erreur(1) < tol) && (Test2.erreur(2) >= tol) )
            q2 = Test2.val(1);
            q3 = Test2_q3(1);
            Err = Test2.erreur(1);
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une seule configuration retournée !!\n');
            return;
        elseif ((Test2.erreur(2) < tol) && (Test2.erreur(1) >= tol) )
            q2 = Test2.val(2);
            q3 = Test2_q3(2);
            Err = Test2.erreur(2);
            Q = [q1 q2 q3]; % Création du vecteur de retour
            fprintf('Calcul de q2 et q3 réussi !!\n');
            fprintf('Une seule configuration retournée !!\n');
            return;
        elseif ((Test2.erreur(1) < tol) && (Test2.erreur(2) < tol) )
            q2(1) = Test2.val(1);
            q2(2) = Test2.val(2);
            q3(1) = Test2_q3(1); q3(2) = Test2_q3(2);
            Err(1) = Test2.erreur(1);Err(2) = Test2.erreur(2);
            Q = [q1 q2(1) q3(1);q1 q2(2) q3(2)]; % Création de la matrice 2 x 3 de retour
            fprintf('Calcul des deux solutions de q2 et q3 réussi !!\n');
            fprintf('Deux configurations retournées !!\n');
            return;
        else
            fprintf('Erreur trop grande, configuraturation retournée, mais autres méthodes préconisé !!\n');
            Q = [q1,Test2.val(1),Test2_q3(1);
                q1,Test2.val(2),Test2_q3(1)];
            Err(1)=  Test2.erreur(1);
            Err(2) = Test2.erreur(2);
            return;
        end
    case 3
        %% ----------------------------------------------------------
        % Nouvelle Méthode 3 :
        [Test3_q1, Test3_q2, Test3_q3] = Calc_Q_P();
        if(any(isnan(Test3_q2.erreur)))
            fprintf('Singularités !! utiliser une autre méthode !!\n');
            return;
        else
            mask = (Test3_q2.erreur < tol);
            positions = find(mask);
            if(~isempty(positions))
                for i=1: length(positions)
                    Q(i,1:3) = [Test3_q1.val(positions(i)) Test3_q2.val(positions(i)) Test3_q3.val(positions(i))];
                    Err(i) = Test3_q2.erreur(positions(i));
                end
                fprintf('Calcul des solutions de Q réussi !!\n');
                fprintf('Configurations retournées !!\n');
                return;
            else
                fprintf('Erreur trop grande, configuraturation retournée, mais autres méthodes préconisé !!\n');
                for i = 1: length(Test3_q2.val)
                    Q(i,:) = [Test3_q1.val(i),Test3_q2.val(i),Test3_q3.val(i)];
                    Err(i) =  Test3_q2.erreur(i);
                end
                return;
            end
        end
    otherwise
        fprintf('Valeur de methode non reconnue. Choissez 0, 1, 2 ou 3.\n');

end
















%% Methode 1 pour le calcul de q2 (en utilisant q1 et q23) connus
% Fonction Calc_q2_PxPy(q_1,q_23)  permettant de calculer q2 (une
% seule solution possible dans ce cas là, avec Px_d, Py_d, Pz_d
    function Q = Calc_q2_PxPy(q_1,q_23)
        fprintf('Utilisation de q1 et q23 pour calculer q2\n');
        if(isnan(q_1) ||(isnan(q_23)))
            Q.val = NaN;
            Q.erreur = NaN;
            fprintf('Impossible de calculer q2 car q1 ou q23 singuliers\n');
        else
            S2 = (Pz_d- r1-d3-l3*sin(q_23)*LeLambda(n))/(LeLambda(n)*l2);
            
            if (abs(sin(q_1)) >=tol)
                fprintf('Utilisation de Px et Pz pour calculer q2\n');
                C2 = (r2*cos(q_1)-Px_d+LeH(n)*d1 - LeLambda(n)*sin(q_1)*(l1+l3*cos(q_23)))/(l2*sin(q_1)*LeLambda(n));
            else
                fprintf('Utilisation de Py et Pz pour calculer q2\n');
                C2 = (-r2*sin(q_1)+Py_d+LeLambda(n)*d2 - LeLambda(n)*cos(q_1)*(l1+l3*cos(q_23)))/(l2*cos(q_1)*LeLambda(n));
        
            end
            if((abs(C2) < tol) && (abs(S2) < tol))
                Q.val = NaN;
                Q.erreur = NaN;
                fprintf('Impossible de calculer q2 car {C2,S2}={0,0}\n')
            else
                Q.val = atan2(S2, C2);
                Q.erreur = Erreur_Pz_d23(Q.val, q_23);
            end
        end
    end

%% Methode 2 pour le calcul de q2 et q3 (en utilisant q1, et l'eq de type 8)
% Fonction Calc_q3_type8(q1, q23)  permettant de calculer q2 et q3 (deux
% solutions possibles pour q2 ainsi que q3), en utilisant l'equation de type
% 8 sur Px_d, Pz_d et prenant q1 connu, et permet de calcule q3 et q2; en
% cas de singularité pour le calcul de q2 on utilise q23 pour le calculer.

    function [Q2, Q3] = Calc_q3_type8(q1, q23)
        fprintf('Utilisation de type8 pour 2 solutions de q2 et q3\n');
        Z2 = (Pz_d-r1-d3)/LeLambda(n);
        if(abs(sin(q1)) >=tol)
            Z1 = (Px_d - LeH(n)*d1- r2*cos(q1))/(-LeLambda(n)* sin(q1)) - l1;
        else
            Z1 = (Py_d - LeLambda(n)*d2- r2*sin(q1))/(LeLambda(n)* cos(q1)) - l1;
        end
        C3 = (Z1^2 + Z2^2 - l2^2 -l3^2) / (2*l2*l3);
        if(1-C3^2 >=0)
            %C3 = (Z1^2 + Z2^2 - l2^2 -l3^2) / (2*l2*l3);
            S3_1 = sqrt(1-C3^2);
            S3_2 = -S3_1;
            Q3(1) = atan2(S3_1, C3);
            Q3(2) = atan2(S3_2, C3);
            B1 = l2 +(l3* C3);
            B2_1 = l3 * S3_1;
            B2_2 = l3 * S3_2;
            if ( (abs(B1^2 + B2_1^2)< tol) ||  ((abs(Z1)< tol) && (abs(Z2) < tol)) )
                fprintf('q2 n"est pas calculable directement, plutot q23- q3\n');
                Q2.val(1) = q23- Q3(1);
                Q2.val(2) = q23- Q3(2);
            else 
                S2_1 = (B1*Z2-B2_1*Z1) / (B1^2+B2_1^2);
                C2_1 = (B1*Z1+B2_1*Z2) / (B1^2+B2_1^2);
                S2_2 = (B1*Z2-B2_2*Z1) / (B1^2+B2_2^2);
                C2_2 = (B1*Z1+B2_2*Z2) / (B1^2+B2_2^2);
                Q2.val(1) = atan2(S2_1,C2_1);
                Q2.val(2) = atan2(S2_2,C2_2);
            end
            Q2.erreur(1) = Erreur_Pz_d(Q2.val(1), Q3(1));
            Q2.erreur(2) = Erreur_Pz_d(Q2.val(2), Q3(2));
        else
            Q2.val = NaN;
            Q2.erreur = NaN;
            Q3 = NaN;
            fprintf('Impossible de calculer q3 et q2 cas singulier pour la méthode\n');
        end
    end

%% Methode 3 pour le calcul de q1, q2 et q3 
% Fonction Calc_q3_type8(q1, q23)  permettant de calculer q2 et q3 (deux
% solutions possibles pour q2 ainsi que q3), en utilisant l'equation de type
% 8 sur Px_d, Pz_d et prenant q1 connu, et permet de calcule q3 et q2; en
% cas de singularité pour le calcul de q2 on utilise q23 pour le calculer.
    function[Q1, Q2, Q3] = Calc_Q_P()
        fprintf('Utilisation de la position désirée pour 4 solutions de q1,q2 et q3\n');
        Pxn = Px_d - LeH(n)*d1;
        Pyn = Py_d - LeLambda(n)*d2;
        P = Pxn^2 + Pyn^2;
        if(P-r1^2>=0)
            Z1_1 = -l1 + sqrt(P-r1^2);
            Z1_2 = -l1 - sqrt(P-r1^2);
            Z2 = (Pz_d - r1-d3)/LeLambda(n);
            C3_1 = (Z1_1^2 + Z2^2 - l2^2 -l3^2) / (2*l2*l3);
            C3_2 = (Z1_2^2 + Z2^2 - l2^2 -l3^2) / (2*l2*l3);
            % Calcul des 2 solutions de q1: q1(1), q1(2)
            if((abs(P-r1^2+r2^2) >= tol)&& ((abs(Pxn)>= tol) || (abs(Pyn) >= tol)))
                z1 = - Pxn/ LeLambda(n);
                z2 = Pyn/  LeLambda(n);
                x1_1 = sqrt(P-r1^2);
                x1_2 = -x1_1;
                x2 = r2* LeLambda(n);
                y1 = - x2;
                y2_1 = x1_1;
                y2_2 = x1_2;
                Sq1_1 = (z1*y2_1 - z2* y1) / (x1_1 *y2_1 - x2*y1);
                Sq1_2 = (z1*y2_2 - z2* y1) / (x1_2 *y2_2 - x2*y1);
                Cq1_1 = (x1_1*z2 - x2* z1) / (x1_1 *y2_1 - x2*y1);
                Cq1_2 = (x1_2*z2 - x2* z1) / (x1_2 *y2_2 - x2*y1);
                Q1.val(1) = atan2(Sq1_1,Cq1_1);
                Q1.val(2) = Q1.val(1);
                Q1.val(3) = atan2(Sq1_2,Cq1_2);
                Q1.val(4) = Q1.val(3);
            else
                fprintf('q1(1) et q1(2) ne sont pas calculables\n');
                Q1.val(1) = NaN;
                Q1.val(2) = NaN;
                Q1.val(3) = NaN;
                Q1.val(4) = NaN;
            end

            if((1-C3_1^2 >=0)&&(1-C3_2^2 >=0))
                fprintf('4 config possible pour q2 et q3\n');
                S3_1 = sqrt(1-C3_1^2);
                S3_2 = -S3_1;
                S3_3 = sqrt(1-C3_2^2);
                S3_4 = -S3_3;
                Q3.val(1) = atan2(S3_1, C3_1);
                Q3.val(2) = atan2(S3_2, C3_1);
                Q3.val(3) = atan2(S3_3, C3_2);
                Q3.val(4) = atan2(S3_4, C3_2);
                B1_1 = l2 +(l3* C3_1);
                B1_2 = l2 +(l3* C3_2);
                B2_1 = l3 * S3_1;
                B2_2 = l3 * S3_2;
                B2_3 = l3 * S3_3;
                B2_4 = l3 * S3_4;
                S2_1 = (B1_1*Z2-B2_1*Z1_1) / (B1_1^2+B2_1^2);
                S2_2 = (B1_1*Z2-B2_2*Z1_1) / (B1_1^2+B2_2^2);
                S2_3 = (B1_2*Z2-B2_3*Z1_2) / (B1_2^2+B2_3^2);
                S2_4 = (B1_2*Z2-B2_4*Z1_2) / (B1_2^2+B2_4^2);
                C2_1 = (B1_1*Z1_1+B2_1*Z2) / (B1_1^2+B2_1^2);
                C2_2 = (B1_1*Z1_1+B2_2*Z2) / (B1_1^2+B2_2^2);
                C2_3 = (B1_2*Z1_2+B2_3*Z2) / (B1_2^2+B2_3^2);
                C2_4 = (B1_2*Z1_2+B2_4*Z2) / (B1_2^2+B2_4^2);
                if( (abs(B1_1^2 + B2_1^2)>= tol) &&  ((abs(Z1_1)>= tol) || (abs(Z2) >= tol)) )
                    if( (abs(B1_2^2 + B2_3^2)>= tol) &&  ((abs(Z1_2)>= tol) || (abs(Z2) >= tol)) )
                        Q2.val(1) = atan2(S2_1,C2_1);
                        Q2.val(2) = atan2(S2_2,C2_2);
                        Q2.val(3) = atan2(S2_3,C2_3);
                        Q2.val(4) = atan2(S2_4,C2_4);

                        Q2.erreur(1) =Erreur_Pz_123(Q1.val(1),Q2.val(1),Q3.val(1));
                        Q2.erreur(2) =Erreur_Pz_123(Q1.val(2),Q2.val(2),Q3.val(2));
                        Q2.erreur(3) =Erreur_Pz_123(Q1.val(3),Q2.val(3),Q3.val(3));
                        Q2.erreur(4) =Erreur_Pz_123(Q1.val(4),Q2.val(4),Q3.val(4));

                    else
                        fprintf('q2(3) et q2(4) ne sont pas calculables\n');
                        Q2.val(1) = atan2(S2_1,C2_1);
                        Q2.val(2) = atan2(S2_2,C2_2);
                        Q2.val(3) = NaN;
                        Q2.val(4) = NaN;
                        Q2.erreur(1) =Erreur_Pz_123(Q1.val(1),Q2.val(1),Q3.val(1));
                        Q2.erreur(2) =Erreur_Pz_123(Q1.val(2),Q2.val(2),Q3.val(2));
                        Q2.erreur(3) =NaN;
                        Q2.erreur(4) =NaN;
                    end
                else
                    if( (abs(B1_2^2 + B2_3^2)>= tol) &&  ((abs(Z1_2)>= tol) || (abs(Z2) >= tol)) )
                        fprintf('q2(1) et q2(2) ne sont pas calculables\n');
                        Q2.val(1) = NaN;
                        Q2.val(2) = NaN;
                        Q2.val(3) = atan2(S2_3,C2_3);
                        Q2.val(4) = atan2(S2_4,C2_4);
                        Q2.erreur(1) =NaN;
                        Q2.erreur(2) =NaN;
                        Q2.erreur(3) =Erreur_Pz_123(Q1.val(3),Q2.val(3),Q3.val(3));
                        Q2.erreur(4) =Erreur_Pz_123(Q1.val(4),Q2.val(4),Q3.val(4));
                    else
                        fprintf('q2(1), q2(2), q2(3), q2(4) ne sont pas calculables\n');
                        Q2.val(1) = NaN;  Q2.val(2) = NaN;
                        Q2.val(3) = NaN;  Q2.val(4) = NaN;
                        Q2.erreur(1) =NaN;Q2.erreur(2) =NaN;
                        Q2.erreur(3) =NaN;Q2.erreur(4) =NaN;
                    end
                end
            elseif((1-C3_1^2 >=0)&&(1-C3_2^2 <0))
                fprintf('2 config possible pour q2 et q3\n');
                 S3_1 = sqrt(1-C3_1^2);
                 S3_2 = -S3_1;
                 Q3.val(1) = atan2(S3_1, C3_1);
                 Q3.val(2) = atan2(S3_2, C3_1);
                 B1_1 = l2 +(l3* C3_1);
                 B2_1 = l3 * S3_1;
                 B2_2 = l3 * S3_2;
                 S2_1 = (B1_1*Z2-B2_1*Z1_1) / (B1_1^2+B2_1^2);
                 S2_2 = (B1_1*Z2-B2_2*Z1_1) / (B1_1^2+B2_2^2);
                
                 C2_1 = (B1_1*Z1_1+B2_1*Z2) / (B1_1^2+B2_1^2);
                 C2_2 = (B1_1*Z1_1+B2_2*Z2) / (B1_1^2+B2_2^2);
                 if( (abs(B1_1^2 + B2_1^2)>= tol) &&  ((abs(Z1_1)>= tol) || (abs(Z2) >= tol)) )
                     Q2.val(1) = atan2(S2_1,C2_1);
                     Q2.val(2) = atan2(S2_2,C2_2);
                     
                     Q2.erreur(1) =Erreur_Pz_123(Q1.val(1), Q2.val(1),Q3.val(1));
                     Q2.erreur(2) =Erreur_Pz_123(Q1.val(2),Q2.val(2),Q3.val(2));
                 else
                     Q2.val(1) = NaN;  Q2.val(2) = NaN;
                     Q2.erreur(1) = NaN; Q2.erreur(2) = NaN;
                     fprintf('q2(1), q2(2) ne sont pas calculables\n');
                 end
            elseif((1-C3_1^2 <0)&&(1-C3_2^2 >=0))
                fprintf('2 config possible pour q2 et q3\n');
                 S3_3 = sqrt(1-C3_2^2);
                 S3_4 = -S3_3;
                 Q3.val(1) = atan2(S3_3, C3_2);
                 Q3.val(2) = atan2(S3_4, C3_2);
                 B1_2 = l2 +(l3* C3_2);
                 B2_3 = l3 * S3_3;
                 B2_4 = l3 * S3_4;
                 S2_3 = (B1_2*Z2-B2_3*Z1_2) / (B1_2^2+B2_3^2);
                 S2_4 = (B1_2*Z2-B2_4*Z1_2) / (B1_2^2+B2_4^2);
                 C2_3 = (B1_2*Z1_2+B2_3*Z2) / (B1_2^2+B2_3^2);
                 C2_4 = (B1_2*Z1_2+B2_4*Z2) / (B1_2^2+B2_4^2);
                 if( (abs(B1_2^2 + B2_3^2)>= tol) &&  ((abs(Z1_2)>= tol) || (abs(Z2) >= tol)) )
                     Q2.val(1) = atan2(S2_3,C2_3);
                     Q2.val(2) = atan2(S2_4,C2_4);
                     Q2.erreur(1) =Erreur_Pz_123(Q1.val(3),Q2.val(1),Q3.val(1));
                     Q2.erreur(2) =Erreur_Pz_123(Q1.val(4),Q2.val(2),Q3.val(2));
                 else
                     Q2.val(1) = NaN;  Q2.val(2) = NaN;
                     Q2.erreur(1) = NaN; Q2.erreur(2) = NaN;
                     fprintf('q2(1), q2(2) ne sont pas calculables\n');
                 end
            else 
                Q2.val(1) = NaN;
                Q2.erreur(1) = NaN;
                Q2.val(2) = NaN;
                Q2.erreur(2) = NaN;
                Q3.val(1) = NaN;
                Q3.val(2) = NaN;
                fprintf('Impossible de calculer q2 et q3 cas singulier pour la méthode\n');
            end
        else
            Q1.val = NaN;
            Q2.val = NaN;
            Q3.val = NaN;
            Q2.erreur = NaN;
            fprintf('Impossible de calculer q1,q2 et q3 cas singulier pour la méthode\n');
        end

    end




    function erreur = Erreur_Pz_d(q2,q3)
        Pz_c = l3*LeLambda(n)*sin(q2+q3)+l2*LeLambda(n)*sin(q2)+r1+d3;
        erreur = abs(Pz_c-Pz_d);
    end
    function erreur = Erreur_Pz_d23(q2,q23)
        Pz_c = l3*LeLambda(n)*sin(q23)+l2*LeLambda(n)*sin(q2)+r1+d3;
        erreur = abs(Pz_c-Pz_d);
    end
    function [erreur_Z, err_q] = Erreur_Pz_123(q1, q2, q3)
        if(isnan(q1)||isnan(q2)|| isnan(q3))
            erreur_Z = NaN; err_q = NaN;
        else
            Pz_c = l3*LeLambda(n)*sin(q2+q3)+l2*LeLambda(n)*sin(q2)+r1+d3;
            Px_c = -LeLambda(n)*(l3*sin(q1)*cos(q2+q3) + sin(q1)*(l1+cos(q2)*l2)-r2*cos(q1)*LeLambda(n)) + d1*LeH(n);
            Py_c = LeLambda(n)*(l3*cos(q1)*cos(q2+q3) + cos(q1)*(l1+cos(q2)*l2)+r2*sin(q1)*LeLambda(n)) + d2*LeLambda(n);
            err_q= sqrt((abs(Pz_c-Pz_d))^2 + (abs(Px_c-Px_d))^2 + (abs(Py_c-Py_d))^2);
            erreur_Z = abs(Pz_c-Pz_d);
        end
    end
end

