function data = stand(base, q_, q_init, t_x, t_z, k)
% Fonction pour ramener les pattes à leur configuration initiale q_init
% en alternant les tripodes par swing, sans bouger la base.
%
% base   : position actuelle de la base (inchangée)
% q_     : configuration articulaire actuelle (cell 1x6)
% q_init : configuration articulaire initiale cible (cell 1x6)
% t_x, t_z : temps pour les phases
% k      : index ou compteur d'appel
%
% Retour : structure data avec trajectoires et configurations

hauteur = 0.05;  % hauteur de levée du swing
q_stance_x = cell(2,6);
for phase = 1:2
    % Définition des tripodes
        if k == 1
              tri1 =[2 3 6] ; 
              tri2 = [1 4 5];
              k = 2;

        else
              tri1 =[1 4 5] ; 
              tri2 = [2 3 6];
              k = 1;
        end

    % Durées de segments pour la trajectoire
    T_seg{1} = t_z;
    T_seg{2} = t_x;
    T_seg{3} = t_z;


% Préparation des trajectoires swing par tripode
q_mat = [];

for i = 1:3
    leg = tri1(i);
    
    % Modèles directs pour positions initiale et cible
    T0 = Model_Direct_Patte(q_{leg}, leg);
    T1 = Model_Direct_Patte(q_init{leg}, leg);
    P_debut = T0(1:3,4)';
    P_fin   = T1(1:3,4)';
    
    % Générer trajectoires pour les 3 DOF
    [q_traj_leg{i}, ~, ~] = Gen_Traj_Swing(leg, P_debut, P_fin, 0, hauteur, ...
                        'tpoly', T_seg, 'rectangle');  % q_traj_leg : 1x3 cell
end

q_mat{phase,1} = [q_traj_leg{1}{1},q_traj_leg{2}{1},q_traj_leg{3}{1}]; % sur z up
q_mat{phase,2} = [q_traj_leg{1}{2},q_traj_leg{2}{2},q_traj_leg{3}{2}]; %sur x 
q_mat{phase,3} = [q_traj_leg{1}{3},q_traj_leg{2}{3},q_traj_leg{3}{3}]; %sur z down 

% % Enregistrer dans la cellule (ex: q_traj_z{k,1} = [N x 9])
% data.q_traj_z = q_mat;
    % Reconstituer les configurations complètes
    
for n = 1:length(t_x)
    bas{phase,n} = base;
    for i = 1:6
        switch i
           case tri1(1)
               q_stance_x{phase,tri1(1)}(n,1:3) = q_mat{phase,2}(n,1:3);
           case tri1(2)
               q_stance_x{phase,tri1(2)}(n,1:3) = q_mat{phase,2}(n,4:6);
           case tri1(3)
               q_stance_x{phase,tri1(3)}(n,1:3) = q_mat{phase,2}(n,7:9);
            case tri2(1)
                q_stance_x{phase,tri2(1)}(n,1:3) = q_{tri2(1)};
            case tri2(2)
                q_stance_x{phase,tri2(2)}(n,1:3) = q_{tri2(2)};

            case tri2(3)
                q_stance_x{phase,tri2(3)}(n,1:3) = q_{tri2(3)};
        end
    end   
end

for j = 1:3
    q_{tri1(j)} = q_init{tri1(j)};

end
data{1,phase}.q_stance_x = q_stance_x(phase,:);
data{1,phase}.q_traj_z = q_mat(phase,:);
data{1,phase}.qs = q_;
data{1,phase}.base = bas(phase,:);
data{1,phase}.tri1 = tri1;
data{1,phase}.tri2 = tri2;
data{1,phase}.k = k;

end

end
