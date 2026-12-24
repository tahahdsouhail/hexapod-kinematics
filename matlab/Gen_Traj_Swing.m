function [q, qd, qdd] = Gen_Traj_Swing(n_Pats, P_debut, P_fin,angle , hauteur, methode, T, chemin)



% Chemin par défaut 'rectangle'
if nargin < 7
    chemin = 'rectangle';
end



% Segmentation des différents temps.
if (strcmp(chemin, 'rectangle'))
    if(size(T,2) == 2)
        t_zd = T{1};
        t_x = T{2};
        t_zf = t_zd;
    elseif(size(T,2) == 3)
        t_zd = T{1};
        t_x = T{2};
        t_zf = T{3};
    elseif(size(T,1) == 1)
        t_zd = T{1};
        t_x = t_zd;
        t_zf = t_zd;
    else 
        error('T est une matrice k x N avec k= {1,2 ou 3} représantant les temps des segements');
    end
    for i =1: length(n_Pats)
        % Calcul des situation des point A, B, C et D du chemin
        % rectangulaire pour la patte n_Pats(i)
        T_debut = transl(P_debut(i,:));
        T_h1 = T_debut*transl(0,0,hauteur);
        T_fin = transl(P_fin(i,:));
        T_h2 = transl(0,0,hauteur)*T_fin;
        % Calcule des variables articulaires de la patte n_Pats pour les points A,
        % B , C et D :
        q_debut = MGI_Base_vers_Patte(T_debut , n_Pats(i), 3); % calcul en prenant que la position désirée
        q_h1 = MGI_Base_vers_Patte(T_h1  , n_Pats(i), 3);
        q_h2 = MGI_Base_vers_Patte(T_h2  , n_Pats(i), 3);
        q_fin = MGI_Base_vers_Patte(T_fin  , n_Pats(i), 3);
        vec = (1:3)+(i-1)*length(n_Pats); % col 1 à 3 puis 4 à 6 etc...

        if (strcmp(methode, 'tpoly') || strcmp(methode, 'lspb') )
            if(mod(n_Pats(i),2)==1)
                [q{1}(:,vec),qd{1}(:,vec),qdd{1}(:,vec)] = mtraj(str2func(methode),q_debut(1,:),q_h1(1,:),t_zd);
                [q{2}(:,vec),qd{2}(:,vec),qdd{2}(:,vec)] = mtraj(str2func(methode),q_h1(1,:),q_h2(1,:),t_x);
                [q{3}(:,vec),qd{3}(:,vec),qdd{3}(:,vec)] = mtraj(str2func(methode),q_h2(1,:),q_fin(1,:),t_zf);
            else
                [q{1}(:,vec),qd{1}(:,vec),qdd{1}(:,vec)] = mtraj(str2func(methode),q_debut(2,:),q_h1(2,:),t_zd);
                [q{2}(:,vec),qd{2}(:,vec),qdd{2}(:,vec)] = mtraj(str2func(methode),q_h1(2,:),q_h2(2,:),t_x);
                [q{3}(:,vec),qd{3}(:,vec),qdd{3}(:,vec)] = mtraj(str2func(methode),q_h2(2,:),q_fin(2,:),t_zf);
            end
        else
            error('methode doit contenir la chaine "tpoly" ou "lspb" ');
        end

    end

elseif (strcmp(chemin, 'rot'))
    if(size(T,2) == 2)
        t_zd = T{1};
        t_x = T{2};
        t_zf = t_zd;
    elseif(size(T,2) == 3)
        t_zd = T{1};
        t_x = T{2};
        t_zf = T{3};
    elseif(size(T,1) == 1)
        t_zd = T{1};
        t_x = t_zd;
        t_zf = t_zd;
    else 
        error('T est une matrice k x N avec k= {1,2 ou 3} représantant les temps des segements');
    end
    for i =1: length(n_Pats)
        % Calcul des situation des point A, B, C et D du chemin
        % rectangulaire pour la patte n_Pats(i)
        T_debut = transl(P_debut(i,:));
        T_h1 = T_debut*transl(0,0,hauteur);
        T_fin = trotz(deg2rad(angle))*T_debut;  %transl(P_fin(i,:));
        T_h2 = transl(0,0,hauteur)*T_fin;
        % Calcule des variables articulaires de la patte n_Pats pour les points A,
        % B , C et D :
        q_debut = MGI_Base_vers_Patte(T_debut , n_Pats(i), 3); % calcul en prenant que la position désirée
        q_h1 = MGI_Base_vers_Patte(T_h1  , n_Pats(i), 3);
        q_h2 = MGI_Base_vers_Patte(T_h2  , n_Pats(i), 3);
        q_fin = MGI_Base_vers_Patte(T_fin  , n_Pats(i), 3);
        vec = (1:3)+(i-1)*length(n_Pats); % col 1 à 3 puis 4 à 6 etc...

        if (strcmp(methode, 'tpoly') || strcmp(methode, 'lspb') )
            if(mod(n_Pats(i),2)==1)
                [q{1}(:,vec),qd{1}(:,vec),qdd{1}(:,vec)] = mtraj(str2func(methode),q_debut(1,:),q_h1(1,:),t_zd);
                [q{2}(:,vec),qd{2}(:,vec),qdd{2}(:,vec)] = mtraj(str2func(methode),q_h1(1,:),q_h2(1,:),t_x);
                [q{3}(:,vec),qd{3}(:,vec),qdd{3}(:,vec)] = mtraj(str2func(methode),q_h2(1,:),q_fin(1,:),t_zf);
            else
                [q{1}(:,vec),qd{1}(:,vec),qdd{1}(:,vec)] = mtraj(str2func(methode),q_debut(2,:),q_h1(2,:),t_zd);
                [q{2}(:,vec),qd{2}(:,vec),qdd{2}(:,vec)] = mtraj(str2func(methode),q_h1(2,:),q_h2(2,:),t_x);
                [q{3}(:,vec),qd{3}(:,vec),qdd{3}(:,vec)] = mtraj(str2func(methode),q_h2(2,:),q_fin(2,:),t_zf);
            end
        else
            error('methode doit contenir la chaine "tpoly" ou "lspb" ');
        end

    end


end


end