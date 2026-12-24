function data = rotate(base,q_,angle,t_x,t_z,k)

if k == 1
        tri1 = [2 3 6]; 
        tri2 = [1 4 5];
        k = 2;
        s = 1;

else
        tri1 = [1 4 5]; 
        tri2 = [2 3 6];
        k = 1;
        s= -1;
end



hauteur = 0.05; % la hauteur max du swing
% P_debut: Matrice contenant les différentes position initales des 3 pattes
% pour le mouvement du swing : patte 2, 3 et 6
P_debut = cell(1,2);
P_fin = cell(1,2);

B0_P_E{tri1(1)} = Model_Direct_Patte(q_{tri1(1)},tri1(1)); %calcul de position des pattes [2 3 6]
B0_P_E{tri1(2)} = Model_Direct_Patte(q_{tri1(2)},tri1(2));
B0_P_E{tri1(3)} = Model_Direct_Patte(q_{tri1(3)},tri1(3));


%alpha   +left -right 
% d_patte = norm(B0_P_E{tri1(1)}(1:2,4));
% 
% 
% % pos_x_base = 2*d_patte*sind(angle/2); % pour calculer la distance sur xy selon l'angle de rotation 
% % pos_x_base = trotz(deg2rad(angle))*B0_P_E{tri1(2)};
% pose_alpha = [0.02 0];%[cosd(angle)*pos_x_base sind(angle)*pos_x_base];% [0.03 0];;%[pos_x_base(1,4) pos_x_base(2,4)];%;0.04  % alpha = 30 =>[0.03464 0.02] // alpha = 45=>[0.02828 0.02828] // alpha = 60=>[0.02 0.03464] 

P_debut{1,1} = [ B0_P_E{tri1(1)}(1:3,4)'
            B0_P_E{tri1(2)}(1:3,4)'
            B0_P_E{tri1(3)}(1:3,4)'];


P_fin{1,1} = P_debut{1,1};
P_fin{1,2} = P_debut{1,1};
P_fin{1,1}(:,1:2) = -s*P_fin{1}(:,1:2) ; %+[ pose_alpha(1) pose_alpha(2)]
P_fin{1,2}(:,1:2) = s*P_fin{1,2}(:,1:2) ; %+[ pose_alpha(1) pose_alpha(2) ]

% Les différents temps pour chaque segment (monté,deplacement, déscente)
T_seg{1} = t_z; T_seg{2} = t_x; T_seg{3} = t_z;

% pour une seul patte 
[q_traj, qd_traj, qdd_traj] = Gen_Traj_Swing(tri1, P_debut{1,1},  P_fin{1,1},angle, hauteur, 'tpoly', T_seg,'rot');

% pour les deux autre pattes
[q_traj1, qd_traj1, qdd_traj1] = Gen_Traj_Swing(tri1, P_debut{1,1},  P_fin{1,2},angle , hauteur, 'tpoly', T_seg,'rot');

q_trajf =cell(2,6);
% pour une seul patte 
q_trajf{1,1} = q_traj{1};
q_trajf{1,2} = q_traj{2};
q_trajf{1,3} = q_traj{3};

% pour les deux autre pattes
q_trajf{2,1} = q_traj1{1};
q_trajf{2,2} = q_traj1{2};
q_trajf{2,3} = q_traj1{3};


%% Génération de trajectoire désirée du centre de la base :

R_traj{1,1} = ctraj(base, base*trotz(deg2rad(angle)) ,length(t_x));



% Pose de la base désirée à partir de la trajectoire
aT_B =cell(2,length(t_x));
% Pose de la base calculé à partir du MGD de la base
aT_B_calc = cell(2,length(t_x));
ERRx = cell(2,length(t_x)); % Les erreurs sur le MGI durant tous le mvt
% la situation (la position est connu mais l'orientation est calculée ) des
% patte de la config (dans notre cas 1,4, 5) tout au long du 
% mouvement dans le repère absolu, calculé à partir du MGI de la base.
aTi_Ex = cell(6,length(t_x)); % Situation de la patte 1, 4 et 5
% Vecteur de variables articulaires pour les pattes (1, 4 et 5) durant la
% trajectoire :
q_calc_x = cell(2,length(t_x)); 
% Vecteur de variables articulaires pour toutes les pattes durant la
% trajectoire stance (1, 4 , 5) en stance et 2,3 et 5 en swing:
q_stance_x = cell(1,6);

aT_E{tri2(1)} = base*Model_Direct_Patte(q_{tri2(1)},tri2(1)); %calcul de position fin de 1er swing [1 4 5]
aT_E{tri2(2)} = base*Model_Direct_Patte(q_{tri2(2)},tri2(2));
aT_E{tri2(3)} = base*Model_Direct_Patte(q_{tri2(3)},tri2(3));
for i = 1:length(t_x)
    % rajout d'une distance pos_x_base à la position sur l'axe x du centre de
    % la base :
    aT_B{1,i} = base; % Situation de la base B en mouvement, au début B=B0
    % Mettre à jour la pose de la base désirée dans le repère absolu:
    aT_B{1,i} =  R_traj{1,1}(:,:,i);  
    
% Modele géometrique inverse de la base pour la config 1 ( les pattes 1,4 et 5):
    if i == 1 
        [q_calc_x{1,i}, aTi_Ex{tri2(1),i},aTi_Ex{tri2(2),i}, aTi_Ex{tri2(3),i}, ERRx{1,i}] = MGI_Base(aT_B{1,i}, aT_E{tri2(1)}(1:3,4), aT_E{tri2(2)}(1:3,4), aT_E{tri2(3)}(1:3,4), tri2(1));
    else
        [q_calc_x{1,i}, aTi_Ex{tri2(1),i},aTi_Ex{tri2(2),i}, aTi_Ex{tri2(3),i}, ERRx{1,i}] = MGI_Base(aT_B{1,i}, aT_E{tri2(1)}(1:3,4), aT_E{tri2(2)}(1:3,4), aT_E{tri2(3)}(1:3,4), tri2(1), ERRx{1,i-1}.Delta);
    end
    % Modele géometrique de la base pour la config 1 ( les pattes 1,4 et 5):
    aT_B_calc{1,i} =  MGD_Base(q_calc_x{1,i}, aTi_Ex{tri2(1),i}, aTi_Ex{tri2(2),i}, aTi_Ex{tri2(3),i}, tri2(1));

    % if k == 2 || n_pas == 2
       for j = 1:6
        switch j
            case tri2(1)
                q_stance_x{1,j}(i,1:3) = q_calc_x{1,i}(1:3); %q1 calculé pour bougé la base
                
            case tri1(1)
                q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,1:3);
                
            case tri1(2)
                q_stance_x{1,j}(i,1:3) = q_trajf{2,2}(i,4:6);  %q0(1,:);
                
            case tri2(2)
                q_stance_x{1,j}(i,1:3) = q_calc_x{1,i}(4:6); %q4 calculé pour bougé la base
                
            case tri2(3)
                q_stance_x{1,j}(i,1:3) = q_calc_x{1,i}(7:9); %q5 calculé pour bougé la base
               
            case tri1(3)
                q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,7:9);
                
        end
       end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

qs=cell(6,1);
for i = 1:6
    switch i 
        case tri2(1)
            qs{i} = q_stance_x{1,i}(end,1:3);
        case tri1(1)
            qs{i} = q_trajf{1,3}(end,1:3);
        case tri1(2)
            qs{i} = q_trajf{2,3}(end,4:6);
        case tri2(2)
            qs{i} = q_stance_x{1,i}(end,1:3);
        case tri2(3)
            qs{i} = q_stance_x{1,i}(end,1:3);
        case tri1(3)
            qs{i} = q_trajf{1,3}(end,7:9);

        otherwise
            disp('erreur')
    end
    
end

    % Return struct with data
    data = struct();
    data.R_traj = R_traj;
    data.q_stance_x = q_stance_x;         % Full joint trajectories (6x1 cell)
    data.q_traj_z = q_trajf;             % Final joint angles after step
    data.base = aT_B_calc;        % Base poses during movement
    data.qs = qs;              %final pose 
    data.k = k;                %si k=1 prochain swing [2 3 6]
    data.tri1 = tri1;
    data.tri2 = tri2;


end