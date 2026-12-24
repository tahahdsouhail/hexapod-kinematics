clear,  clc ,close all


% fonctions utiles et rapides :
LeLambda = @(t) (-1)^t;
LeH = @(u) ((-1)^u -2*u+7)/4;

%Les paramêtres du robot en (m)%
l1 = 0.055635; 
l2 = 0.07;
l3 = 0.1148;
r1 = 0.0047;
r2 = 0.0051;

body_length = 0.19;
body_width = 0.15;
d1 = body_length/2;
d2 = body_width/2;
h = 0.006;
E_P = 0.0106; %extremité de la plateforme par rapport à l'axe de q1

% fonction qui permet de calculer la matrice de passe de la base au centre 
% O_i (le repère 0 de la patte i) en fonction de i:
LaBase=  @(i)  [0 -LeLambda(i) 0 LeH(i)*d1; LeLambda(i) 0 0 LeLambda(i)*d2;
        0 0 1 h;0 0 0 1];

beta = atan2(d1,body_width); % offset sur l'angle des pattes de devant et arrières
OFFSETS = [beta, -beta, 0, 0, -beta, beta];%offset des pattes
% Limites articulaires lim_q(j,k) pour la patte (j), articulation (k)
lim_q(1,1,:) = [-45*(pi/180), 65*(pi/180)];
lim_q(2,1,:) = [-70*(pi/180), 35*(pi/180)];
lim_q(3,1,:) = [-40*(pi/180), 50*(pi/180)];
lim_q(4,1,:) = [-45*(pi/180), 30*(pi/180)];
lim_q(5,1,:) = [-75*(pi/180), 40*(pi/180)];
lim_q(6,1,:) = [-50*(pi/180), 75*(pi/180)];
for i = 1:6
    lim_q(i,2,:) = [-pi/2, pi/2];
    lim_q(i,3,:) = [(180-145)*(pi/180) (180-30)*(pi/180)];
end
%% Leg Definitions des pattes via la classe Link
% ====================================
fprintf('definition des modeles de pattes\n');

%L = cell(3,6);
%Leg = cell(1,6);
%LeLegs = cell(1,6);
for i = 1:6 
    L(1,i) = Link('revolute', 'd', r1, 'a', 0, 'alpha', 0, 'modified', 'offset', 0*OFFSETS(i), 'qlim', lim_q(i,1,:));      
    L(2,i) = Link('revolute', 'd', r2, 'a', l1, 'alpha', (LeLambda(i))*pi/2, 'modified', 'offset', 0, 'qlim', lim_q(i,2,:));    
    L(3,i) = Link('revolute', 'd', 0, 'a', l2, 'alpha', 0, 'modified', 'offset', -0*LeLambda(i)*pi/2, 'qlim', lim_q(i,3,:));
    end_effector =  [0 LeLambda(i) 0 l3;0 0 LeLambda(i) 0;1 0 0 0;0 0 0 1];
    la_base= [0 -LeLambda(i) 0 LeH(i)*d1; LeLambda(i) 0 0 LeLambda(i)*d2;
        0 0 1 h;0 0 0 1]; %matrice de passage du centre de la base B à O{i}
    LeLegs{i}= sprintf('leg%d',i);
    Leg(i) = SerialLink(L(:,i), 'name', LeLegs{i});
    Leg(i).tool = end_effector;
    Leg(i).base = la_base;
end

%% Initialisation des différentes poses des pattes et centre de la base
% dans le repère absolu: 

pos_init_base = 0.10; %position initiale de la base à 15cm du sol
pos_x_base = 0.04; %position finale de la base avec un déplacement de 4cm
                    %sur l'axe X de la base
y = 0.18;
% Pose du centre de la base initiale B0 dans le repère absolu
aT_B0 = transl(0,0,pos_init_base);

% Les matrices de TH initiales de l'extrémité de chaque patte (i) dans le
% repère absolu a^T{i}_E: 
aT_E{1}= transl(r2+d1,-y,0.0)*trotx(pi/2);  
%Offset sur q1 de l'articulation 1 : 
q0_ = MGI_Base_vers_Patte(aT_B0 \ aT_E{1},1);
q0_(1,1) = q0_(1,1) + OFFSETS(1);
aT_E{1}=aT_B0*Model_Direct_Patte(q0_(1,:) , 1);


aT_E{2}= transl(r2+d1,y,0.0)*trotx(-pi/2);
%Offset sur q2 de l'articulation 2 : 
q0_ = MGI_Base_vers_Patte(aT_B0 \ aT_E{2},2);
q0_(2,1) = q0_(2,1) + OFFSETS(2);
aT_E{2}=aT_B0*Model_Direct_Patte(q0_(2,:) , 2);

aT_E{3}= transl(r2,-y,0.0)*trotx(pi/2);
aT_E{4}= transl(r2,y,0.0)*trotx(-pi/2);

aT_E{5}= transl(r2-d1,-y,0.0)*trotx(pi/2);
%Offset sur q1 de l'articulation 5 : 
q0_ = MGI_Base_vers_Patte(aT_B0 \ aT_E{5},5);
q0_(1,1) = q0_(1,1) + OFFSETS(5);
aT_E{5}=aT_B0*Model_Direct_Patte(q0_(1,:) , 5);

%Offset sur q1 de l'articulation 6 : 
aT_E{6}= transl(r2-d1,y,0.0)*trotx(-pi/2);
q0_ = MGI_Base_vers_Patte(aT_B0 \ aT_E{6},6);
 q0_(2,1) = q0_(2,1) + OFFSETS(6);
 aT_E{6}=aT_B0*Model_Direct_Patte(q0_(2,:) , 6);


% Nouvelle pose des des points O_{i} dans le repère absolu (pour la
% position de la base initiale B0 ==> aT_O_{i} = aT_B0 x B0^T_O_{i}
for i=1:6
    Leg(i).base = aT_B0*Leg(i).base.T;
end

B0_T_E = cell(1,6); % La pose de la patte{i} dans le repère de la base B0
q_init = cell(1,6); % les vecteur de variables articulaires pour la pose 
                    % initiale des  différentes pattes (i) ==> q_init{i}
B0_P_E = cell(1,6); % La position de la patte{i} dans le repère de la base B0
for i = 1:6
    B0_T_E{i} = aT_B0 \ aT_E{i}; % Calcul de La pose de la patte{i} dans B0
    B0_P_E{i} = B0_T_E{i}(1:3,4)'; %vecteur [Px Py Pz] pour chaque patte {i}
    q0_ = MGI_Base_vers_Patte(B0_T_E{i},i); % Calcul des variables articulaires initiales
    if(size(q0_,1)>1 ) %si il y a plusieurs solutions
        if(mod(i,2)==1)
            q_init{i} = q0_(1,:); % prendre la première pour ceux de droite
        else
            q_init{i} = q0_(2,:); % prendre la seconde pour ceux de gauche 
        end
    else
        q_init{i} = q0_; % prendre l'unique solution
    end
    %q_init{i}(1) =q_init{i}(1)+OFFSETS(i);  %Offset des différentes pattes
end

% N_pas = 1;
% pas_de_marche = 0.07;
% % angle = [0 0 45 45 -45 -45 -135 -135 135 135 180 180];
% angle = 0 ;
% dt = 0.1; % le pas 
% t_z = 0:dt:0.3; % temps de monté et descente de la patte durant le swing  0.3
% t_x = 0:dt:0.2; % temps de translation de la patte dans le chemin du rect  0.4
% 
% % Résultat renvoyé par la fonction walk (structure de données)
% % q_stance_x : trajectoires articulaires des deux tripodes pendant la période t_x
% % q_traj_z   : trajectoire verticale (axe z) des pattes en phase de swing (montée/descente)
% % base       : matrice de transformation homogène de la base
% % qs         : configuration finale de l’ensemble des pattes du robot
% % [q_stance,q_swing,mgd_base_stance,traj_base] = walk(base_prev,distance,q_prev)
% % Initial walk
% D_total = 2;               % Total distance to walk (in meters)
% step_count = floor((D_total-0.04) / pas_de_marche)+2 ;
% 
% if length(angle)>1
% step_count = length(angle)+1;
% N_pas = 2;
% pas_de_marche = 0.04;
% end
% 
% 
% data = cell(1, step_count-1);
% 
% %pas initial
% data{1} = walk(transl(0, 0, 0.10), 0.04, q_init, angle(1), t_z, t_x, N_pas, 1);
% 
% % les pas de i=2 a i 
% for i = 2:step_count-1
%     base_prev = data{i-1}.base{N_pas, end};
%     q_prev = data{i-1}.qs;
%     k_prev = data{i-1}.k;
% 
%     theta = angle(min(i, length(angle))); % Avoid exceeding angle array
%     data{i} = walk(base_prev, pas_de_marche, q_prev, theta, t_z, t_x, N_pas, k_prev);
% end
% delta_d = D_total-norm(data{end}.base{N_pas, end}(1:2,4));
% 
% if length(angle)>1
% delta_d = 0;
% theta = 45;
% D_total = 0.5; 
% end
% % le dernier pas si delta_d ~= 0
% if delta_d ~=0
% data{i+1} = walk(data{end}.base{N_pas, end}, delta_d, data{end}.qs, angle(1), t_z, t_x, N_pas, data{end}.k);
% end

N_pas = 1;
pas_de_marche = 0.06;

dt = 0.1; % le pas 
t_z = 0:dt:0.4; % temps de monté et descente de la patte durant le swing  0.3
t_x = 0:dt:0.4; % temps de translation de la patte dans le chemin du rect  0.4
% angle = [0 0 45 45 -45 -45 -135 -135 135 135 180 180 90 90 ];
destination = [
0 0.3 0.1;
% 0.2 0.3 0.1;
% 0.2 0.3 0.1;
];


% % Parameters
% rx = 2;           % Radius along X-axis
% ry = 2;           % Radius along Y-axis
% z  = 0.1;         % Fixed Z value
% num_points = 20;  % Number of trajectory points
% 
% % Generate semicircle in XY plane
% theta = linspace(pi, 0, num_points);
% x = rx * cos(theta)';
% y = ry * sin(theta)';
% z_fixed = z * ones(num_points, 1);
% 
% 
% 
% % Shift so that the new starting point is at (0, 0, z)
% x = x - x(1);
% y = y - y(1);
% % Remove the first point (start from the second point)
% x = x(2:end);
% y = y(2:end);
% z_fixed = z_fixed(2:end);
% % Final trajectory
% segments = [x, y, z_fixed];
% 
% % % Optional: visualize
% % figure;
% % plot3(segments(:,1), segments(:,2), segments(:,3), 'ro-');
% % xlabel('X'); ylabel('Y'); zlabel('Z');
% % title('Semicircle starting at (0, 0, 0.1)');
% % grid on; axis equal;
% 
% 
% % Correct time vector length: should be one less than number of points
% T_total = 1.5;  % Total duration of motion
% time = (T_total / (num_points-1)) * ones(1, num_points - 1);  % Now correct
% 
% % Call mstraj: it expects time vector of length = number of segments
% p = mstraj(segments, [], time, segments(1,:), 0.01, [0.01 0.06*ones(1,size(theta,2))]);

angle = [];
% type de marche 1 ligne droite
% type de marche 2 selon les angles 
type_de_marche = 1;
[data, theta, D_total] = move(q_init,pas_de_marche,destination,angle,t_x,t_z,type_de_marche);


data_all = {};  % Initialize output
index = 1;

for i = 1:size(data, 1)
    for k = 1:size(data, 2)
        if ~isempty(data{i, k})  % Only keep non-empty cells
            data_all{index} = data{i, k};
            index = index + 1;
        end
    end
end

theta = 45;
D_total = 0.5;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Animation Setup 
fprintf('\nanimate\n');
figure
Ll ={'k', 'LineWidth', 1};
plotopt = {'linkcolor','b', 'toolcolor','b' ,'jointlen',2,'jointdiam',1,'noname','noraise', 'nobase', 'noshadow', 'wrist', 'nojaxes', 'delay', 0,'trail',Ll};
% Visualization setup
hold on;
plateforme(d1+E_P, d2+E_P, h+0.02,transl(0,0,pos_init_base));
%Le sol
xlim = [min(0, cosd(theta)*D_total) - 0.5, max(0, cosd(theta)*D_total) + 0.5];
ylim = [min(-d2 - E_P - 0.3, sind(theta)*D_total - 0.3), ...
        max(d2 + E_P + 0.5, sind(theta)*D_total + 0.5)];
zlim = [-0.1, h + 0.2];

patch([xlim(1) xlim(1) xlim(2) xlim(2)], ...
      [ylim(1) ylim(2) ylim(2) ylim(1)], ...
      [0 0 0 0], ...
      'FaceColor', 'cyan', 'FaceAlpha', 0.3);

axis([xlim, ylim, zlim]);

% Dessin de la pose initiale des différentes pattes
for i = 1:6
%     q_init{i}(1,1) = q_init{i}(1,1) + OFFSETS(i); % offset
    Leg(i).plot(q_init{i}, plotopt{:}); 
end
hold off;

animateWalk(data_all{:});


%%
function animateWalk(varargin)
    % ANIMATEWALK Animates multiple walk sequences
    % Usage: animateWalk(data1, data2, ..., dataN)
    % Automatically uses required variables from workspace

    % Get required variables from base workspace
    Leg = evalin('base', 'Leg');
    LaBase = evalin('base', 'LaBase');
    t_x = evalin('base', 't_x');
    pos_init_base = evalin('base', 'pos_init_base');
    d1 = evalin('base', 'd1');
    d2 = evalin('base', 'd2');
    E_P = evalin('base', 'E_P');
    h = evalin('base', 'h');
    N_pas = evalin('base','N_pas');
    D_total = evalin('base','D_total');
    theta = evalin('base','theta');

    % Count how many data structures were provided
    numDatasets = nargin;

    % Process each dataset in sequence
    for data_idx = 1:numDatasets
        data = varargin{data_idx};
        % pause,

        % Your original animation code exactly as provided
        for k = 1:N_pas
            % Swing phase 1 (lifting legs)
            for i = 1:size(data.q_traj_z{k,1},1)
                if k==1
                    Leg(data.tri1(1)).animate(gait(data.q_traj_z{k,1}(:,1:3), i, 0, 0));
                    Leg(data.tri1(2)).animate(gait(data.q_traj_z{k,1}(:,4:6), i, 0, 0));
                    Leg(data.tri1(3)).animate(gait(data.q_traj_z{k,1}(:,7:9), i, 0, 0));
                else
                    Leg(data.tri2(1)).animate(gait(data.q_traj_z{k,1}(:,1:3), i, 0, 0));
                    Leg(data.tri2(2)).animate(gait(data.q_traj_z{k,1}(:,4:6), i, 0, 0));
                    Leg(data.tri2(3)).animate(gait(data.q_traj_z{k,1}(:,7:9), i, 0, 0));
                end
                drawnow;
            end
            

            % Stance phase
            for V=1:length(t_x)
                delete(findobj(gca, 'Type', 'patch', 'Tag', 'LaBase'));
                hold on;
                % plateforme(data.base{k,V}(1,4),data.base{k,V}(2,4), pos_init_base,d1+E_P, d2+E_P, h+0.02,data.base{k,V});
                % plateforme(data.X_traj{1,k}(V,1),data.X_traj{1,k}(V,2), pos_init_base,d1+E_P, d2+E_P, h+0.02);
                plateforme(d1+E_P, d2+E_P, h+0.02,data.base{k,V}); 
                xlim = [min(0, cosd(theta)*D_total) - 0.5, max(0, cosd(theta)*D_total) + 0.5];
                ylim = [min(-d2 - E_P - 0.3, sind(theta)*D_total - 0.3), ...
                max(d2 + E_P + 0.5, sind(theta)*D_total + 0.5)];
                zlim = [-0.1, h + 0.2];          
                patch([xlim(1) xlim(1) xlim(2) xlim(2)], ...
                [ylim(1) ylim(2) ylim(2) ylim(1)], ...
                [0 0 0 0], ...
                'FaceColor', 'cyan', 'FaceAlpha', 0.3);

                axis([xlim, ylim, zlim]);
                for i=1:6
                    Leg(i).base = data.base{k,V}*LaBase(i);
                end
                for i = 1:6
                    Leg(i).animate(gait(data.q_stance_x{k,i}(V,1:3), V, 0, 0));
                end
                drawnow;
                hold off;
            end
          

            % Swing phase 3 (lowering legs)
            for i = 1:size(data.q_traj_z{k,3},1)
                if k==1
                    Leg(data.tri1(1)).animate(gait(data.q_traj_z{k,3}(:,1:3), i, 0, 0));
                    Leg(data.tri1(2)).animate(gait(data.q_traj_z{k,3}(:,4:6), i, 0, 0));
                    Leg(data.tri1(3)).animate(gait(data.q_traj_z{k,3}(:,7:9), i, 0, 0));
                else
                    Leg(data.tri2(1)).animate(gait(data.q_traj_z{k,3}(:,1:3), i, 0, 0));
                    Leg(data.tri2(2)).animate(gait(data.q_traj_z{k,3}(:,4:6), i, 0, 0));
                    Leg(data.tri2(3)).animate(gait(data.q_traj_z{k,3}(:,7:9), i, 0, 0));
                end
                drawnow;
            end
         
        end
    end
end

function plateforme(d1, d2, h, T)
    % d1, d2: half-dimensions in x and y
    % h: height of the platform
    % T: 4x4 transformation matrix (SE(3))

    % Define vertices in local frame
    verts_local = [ ...
         d1,  d2, 0;
        -d1,  d2, 0;
        -d1, -d2, 0;
         d1, -d2, 0;
         d1,  d2, h;
        -d1,  d2, h;
        -d1, -d2, h;
         d1, -d2, h
    ];

    % Convert to homogeneous coordinates
    verts_local_hom = [verts_local, ones(8,1)];

    % Transform to global coordinates
    verts_global = (T * verts_local_hom')';
    Sommets = verts_global(:,1:3);

    % Face definitions
    faces = [1 2 3 4; 5 6 7 8;
             1 2 6 5; 2 3 7 6;
             3 4 8 7; 4 1 5 8];

    % Draw platform
    patch('Vertices', Sommets, 'Faces', faces, ...
          'FaceColor', 'r', 'FaceAlpha', 0.5, ...
          'EdgeColor', 'k', 'LineWidth', 1.5, ...
          'Tag', 'LaBase');
end

function [dq ,ddq, t]=profile(p)
dt = 0.01;
t = (0:length(p)-1)'*dt;

% init vitesses et acc
vx(1)=0;vy(1)=0;vz(1)=0;
ax(1)=0;ay(1)=0;az(1)=0;

%calc des vitesses
for i=2:length(p)
    if size(p,2) == 1
       vx(i)=(p(i,1)-p(i-1,1))/dt;
    else
    vx(i)=(p(i,1)-p(i-1,1))/dt;
    vy(i)=(p(i,2)-p(i-1,2))/dt;
    vz(i)=(p(i,3)-p(i-1,3))/dt;
    end
end


%calc des acc 
for i=2:length(vx)
    if size(p,2) == 1
        ax(i)=(vx(i)-vx(i-1))/dt;
    else
    ax(i)=(vx(i)-vx(i-1))/dt;
    ay(i)=(vy(i)-vy(i-1))/dt;
    az(i)=(vz(i)-vz(i-1))/dt;
    end
end


if size(p,2) == 1
dq = vx';
ddq = ax';
else
dq = [vx' vy' vz'];
ddq = [ax' ay' az'];
end
end

function [data, theta, D_total] = move(q_init, pas_de_marche, destination, angle, t_x, t_z, type_de_marche)

    threshold = 1e-4;     % Minimum change to trigger movement
    N_pas = 1;
    ii = 1;               % Actual data index
    tol = 1e-4;
    step_count_prev = 0;

    for i = 1:size(destination, 1)
        data{ii,1} = struct();

        % Skip if no movement from previous point
        if i > 1
            delta = norm(destination(i,1:2) - destination(i-1,1:2));
        else
            delta = norm(destination(i,1:2));
        end
        if delta < threshold
            continue;  % Skip this point
        end

        % Compute angle and distance
        switch type_de_marche
            case 1
                if i == 1
                    angle(i) = atan2d(destination(i,2), destination(i,1));
                    angle_de_marche = angle(i);
                    D_total = norm(destination(i,1:2));
                    step_count = floor((D_total - 0.03) / pas_de_marche) ;
                else
                    vec = destination(i,1:2) - destination(i-1,1:2);
                    angle(i) = atan2d(vec(2), vec(1)) - angle(i-1);
                    angle_de_marche = angle(i-1)+ angle(i);
                    D_total = norm(vec);
                    step_count = floor((D_total - 0.03)/pas_de_marche) ;
                end

            case 2
                step_count = length(angle) + 1;
                pas_de_marche = 0.04;
                D_total = 0.5;
            otherwise
                error('Invalid type_de_marche');
        end



        % ii = 1 pour attiende le premier point depuis le centre 
        if ii == 1
            %si l'angle ~=0 tmp calcule le nombre de pas pour attiendre
            %l'orientation desiree 
            if angle(i) ~= 0 
               % la rotation 
               tmp = rotation(transl(0, 0, 0.10), angle(i), q_init, t_x, t_z, 1);
               tmp1 = stand(tmp{end}.base{1,end}, ...
                   tmp{end}.qs, q_init, t_x, t_z,tmp{end}.k);
               tmp = [tmp,tmp1];
               [data{ii, 1:numel(tmp)}] = tmp{:};

               % la marche
               data{ii,size(data,2)+1} = walk(data{ii,size(data,2)}.base{1,end}, ...
                   0.03, data{ii,size(data,2)}.qs, angle(i),t_z, t_x, N_pas, data{ii,size(data,2)}.k);
            % si l'angle =0 donc faire le premier pas directement 
            else 
               data{ii,1} = walk(transl(0,0,0.10), 0.03, q_init, angle(i), ...
                  t_z, t_x, N_pas, 1);
            end
        % si le chemin contien plusieur points intermidiare 
        else
            %meme chose comme ii=1 sauf pour le point de depart de la base 
            if angle(i) ~= 0 
                 tmp =rotation(data{ii-1,end}.base{N_pas,end}, angle(i), ...
                     data{ii-1,end}.qs, t_x, t_z, data{ii-1,end}.k);
                 [data{ii, 1:numel(tmp)}] = tmp{:};

               tmp1 = stand(tmp{end}.base{1,end}, ...
                   tmp{end}.qs, q_init, t_x, t_z,tmp{end}.k);
               tmp = [tmp,tmp1];
               [data{ii, 1:numel(tmp)}] = tmp{:};

                 % si la distance est inferiure de le pas de marche en 
                 % prend la distance totale
                 if D_total < pas_de_marche
                     data{ii,size(data{ii},2)+1} = walk(data{ii,size(data{ii-1},2)}.base{1,end}, D_total, ...
                     data{ii-1,size(data,2)}.qs, angle_de_marche, t_z, t_x, N_pas, data{ii-1,1}.k); % angle(1)
                 % sinon en fait un pas complet 
                 else
                     data{ii,2} = walk(data{ii,size(tmp,2)}.base{1,end}, pas_de_marche, ...
                              data{ii,size(tmp,2)}.qs, angle_de_marche, t_z, t_x, N_pas, data{ii,size(tmp,2)}.k);% angle(1)
                 end
            %si l'angle est 0 en fait la marche direct selon D_totale
            else
                 if D_total < pas_de_marche
                     data{ii,1} = walk(data{ii-1,step_count_prev}.base{1,end}, D_total, ...
                     data{ii,step_count_prev}.qs, angle_de_marche, t_z, t_x, N_pas, data{ii-1,step_count_prev}.k); % angle(1)

                 else
                     data{ii,1} = walk(data{ii-1,step_count_prev}.base{1,end}, pas_de_marche, ...
                        data{ii-1,step_count_prev}.qs, angle_de_marche, t_z, t_x, N_pas, data{ii-1,step_count_prev}.k);% angle(1)
                 end

            end
        end

        % calcule des pas pour atteindre la destination 
        k = sum(~cellfun('isempty', data(ii, :)))+1;
        for j = 1:step_count
            base_prev = data{ii,k-1}.base{N_pas,end};
            q_prev = data{ii,k-1}.qs;
            k_prev = data{ii,k-1}.k;

            theta = angle(min(k, length(angle(i))));
            if ii == 1
            data{ii,k} = walk(base_prev, pas_de_marche, q_prev, angle(i), t_z, t_x, N_pas, k_prev);
            else
                data{ii,k} = walk(base_prev, pas_de_marche, q_prev, angle_de_marche, t_z, t_x, N_pas, k_prev);
            end

            k = k+1;
        end

       
            if i ==size(destination, 1)
                 % calcul de distance restante apres la marche 
        if ii == 1
            delta_d = D_total - norm(data{ii,k-1}.base{N_pas,end}(1:2,4));
        else
            delta_d = D_total - norm(data{ii,k-1}.base{N_pas,end}(1:2,4) - ...
                                     data{ii-1,step_count_prev}.base{N_pas,end}(1:2,4));
        end
        
        % si l'erreur est superieur de la tol on fait un pas en plus 
        if delta_d >= tol || delta_d <=-tol
            if delta_d <0 
                delta_d = -delta_d;
            end
            data{ii,k} = walk(data{ii,k-1}.base{1,end}, ...
                delta_d,data{ii,k-1}.qs, angle_de_marche, t_z, t_x, N_pas, data{ii,k-1}.k);




            tmp2 = stand(data{ii,k}.base{1,end}, ...
                   data{ii,k}.qs, q_init, t_x, t_z,data{ii,k}.k);
            data{ii,size(data,2)+1} = tmp2{1};
            data{ii,size(data,2)+1} = tmp2{2};
            end

        else
        end
        step_count_prev = size(data,2);
        ii = ii + 1;  % pass au point suivant 
        
    end
end

function data = rotation(base,total_angle,q_init,t_x,t_z,k_prev)
tol = 2;


% angle = deg2rad(angle_d);

    angle_d = sign(total_angle)*10 ;
    step_count = abs(floor(total_angle/angle_d))+1;
    if total_angle < tol && total_angle > -tol
        data{1} = rotate(base,q_init,total_angle,t_x,t_z,k_prev);
    else
        data{1} = rotate(base,q_init,angle_d,t_x,t_z,k_prev);
    end

% data{1} = rotate(base,q_init,angle_d,t_x,t_z,1);
for i = 2:step_count-1
    base_prev = data{i-1}.base{1, end};
    q_prev = data{i-1}.qs;
    k_prev = data{i-1}.k;

    data{i} = rotate(base_prev,q_prev,angle_d,t_x,t_z,k_prev);
end

[theta, sgn] = tr2angvec(data{end}.base{1,end});
delta_a = total_angle - rad2deg(theta)*sgn(3); 


if delta_a >= tol || delta_a < -tol
    data{size(data,2)+1} =rotate(data{end}.base{1, end},data{end}.qs,delta_a,t_x,t_z,data{end}.k);
end
end

function data = walk(base,pos_x_base,q_,alpha,t_z,t_x,n_pas,k)

%alpha   +left -right 
pose_alpha =[cosd(alpha)*pos_x_base sind(alpha)*pos_x_base] ;%;0.04  % alpha = 30 =>[0.03464 0.02] // alpha = 45=>[0.02828 0.02828] // alpha = 60=>[0.02 0.03464] 
% pose_alpha = [pos_x_base 0];

if n_pas == 2 
    tri1 = [2 3 6];
    tri2 = [1 4 5];
else
    if k == 1
        tri1 = [2 3 6]; 
        tri2 = [1 4 5];
        k = 2;
    else
        tri1 = [1 4 5]; 
        tri2 = [2 3 6];
        k = 1;
    end
end

hauteur = 0.05; % la hauteur max du swing
% P_debut: Matrice contenant les différentes position initales des 3 pattes
% pour le mouvement du swing : patte 2, 3 et 6
P_debut = cell(1,2);
P_fin = cell(1,2);

B0_P_E{tri1(1)} = Model_Direct_Patte(q_{tri1(1)},tri1(1)); %calcul de position des pattes [2 3 6]
B0_P_E{tri1(2)} = Model_Direct_Patte(q_{tri1(2)},tri1(2));
B0_P_E{tri1(3)} = Model_Direct_Patte(q_{tri1(3)},tri1(3));

P_debut{1,1} = [ B0_P_E{tri1(1)}(1:3,4)'
            B0_P_E{tri1(2)}(1:3,4)'
            B0_P_E{tri1(3)}(1:3,4)'];



P_fin{1,1} = P_debut{1,1};
P_fin{1,1}(:,1:2) = P_fin{1,1}(:,1:2)+ [pos_x_base 0] ; %pose_alpha




% Les différents temps pour chaque segment (monté,deplacement, déscente)
T_seg{1} = t_z; T_seg{2} = t_x; T_seg{3} = t_z;

angle = 0;
[q_traj, qd_traj, qdd_traj] = Gen_Traj_Swing(tri1, P_debut{1,1}, P_fin{1,1},angle, hauteur, 'tpoly', T_seg,'rectangle');

q_trajf =cell(2,3);
q_trajf{1,1} = q_traj{1};
q_trajf{1,2} = q_traj{2};
q_trajf{1,3} = q_traj{3};

% juste pour comparaison des methode 
[q_traj_lspb, qd_traj, qdd_traj] = Gen_Traj_Swing(tri1, P_debut{1,1}, P_fin{1,1},alpha, hauteur, 'lspb', T_seg,'rectangle');

q_trajf_lspb =cell(2,3);
q_trajf_lspb{1,1} = q_traj_lspb{1};
q_trajf_lspb{1,2} = q_traj_lspb{2};
q_trajf_lspb{1,3} = q_traj_lspb{3};
%% Génération de trajectoire désirée du centre de la base :

% Géneration de trajectoire de la base en allant de 0 à 4 cm sur l'axe X.
% le temps correspend au même temps de déplacement dans lee swing t_x
X_traj{1,1}(:,1:2) = mtraj(@tpoly , base(1:2,4)', base(1:2,4)'+pose_alpha, t_x);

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
q_stance_x = cell(2,6);


aT_E{tri2(1)} = base*Model_Direct_Patte(q_{tri2(1)},tri2(1)); %calcul de position fin de 1er swing [1 4 5]
aT_E{tri2(2)} = base*Model_Direct_Patte(q_{tri2(2)},tri2(2));
aT_E{tri2(3)} = base*Model_Direct_Patte(q_{tri2(3)},tri2(3));
for i = 1:length(t_x)
    % rajout d'une distance pos_x_base à la position sur l'axe x du centre de
    % la base :
    aT_B{1,i} =base; % Situation de la base B en mouvement, au début B=B0
    % Mettre à jour la pose de la base désirée dans le repère absolu:
    aT_B{1,i}(1:2,4) =  X_traj{1,1}(i,1:2);  
    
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
                q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,4:6);  %q0(1,:);
                
            case tri2(2)
                q_stance_x{1,j}(i,1:3) = q_calc_x{1,i}(4:6); %q4 calculé pour bougé la base
                
            case tri2(3)
                q_stance_x{1,j}(i,1:3) = q_calc_x{1,i}(7:9); %q5 calculé pour bougé la base
               
            case tri1(3)
                q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,7:9);
                
        end
       end

end

% Mise à jour de la position des pattes 2,3 et 6 pour le début du swing
% La position de la patte{i} dans le repère de la base Bi (après fin du 1er
% mouvement), ainsi que la situation Tx:

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if n_pas == 2 
Bx_P_E = cell(1,6); 
Bx_T_E = cell(1,6);
for i = 1:6
    if(any(i==tri1))
        switch i
            case 2
                Bx_T_E{i} = Model_Direct_Patte(q_trajf{1,3}(end,1:3) , i);
            case 3
                Bx_T_E{i} = Model_Direct_Patte(q_trajf{1,3}(end,4:6) , i);
            case 6
                Bx_T_E{i} = Model_Direct_Patte(q_trajf{1,3}(end,7:9) , i);
        end
        aTi_Ex{i} =aT_B_calc{1,end}*Bx_T_E{i};
    else
        Bx_T_E{i} = aT_B_calc{1,end} \ aTi_Ex{i,end}; % Calcul de La pose de la patte{i} dans Bc
    end
    Bx_P_E{i} = Bx_T_E{i}(1:3,4)'; %vecteur [Px Py Pz] pour la patte {i}
end



k =1; % le dernier swing [1 4 5] 
P_debut{1,2} = [ Bx_P_E{tri2(1)}
                 Bx_P_E{tri2(2)}
                 Bx_P_E{tri2(3)}];

P_fin{1,2} = P_debut{1,2};
P_fin{1,2}(:,1:2) = P_fin{1,2}(:,1:2) + pose_alpha; 
% génération de traj du swing des pattes 1, 4 et 5 après le 1er mvt:
[q_traj2, qd_traj2, qdd_traj2] = Gen_Traj_Swing(tri2, P_debut{1,2}, P_fin{1,2} , hauteur, 'tpoly', T_seg);
q_trajf{2,1} = q_traj2{1};
q_trajf{2,2} = q_traj2{2};
q_trajf{2,3} = q_traj2{3};

%% stance 2
X_traj{1,2}(:,1:2) = mtraj(@tpoly ,aT_B_calc{1,end}(1:2,4)', aT_B_calc{1,end}(1:2,4)'+pose_alpha, t_x);

for i = 1:length(t_x)
    % rajout d'une distance pos_x_base à la position sur l'axe x du centre de
    % la base :
    aT_B{2,i} =aT_B_calc{1:2,end}; % Situation de la base B en mouvement, au début B=Bx (du mvt précédent)
    % Mettre à jour la pose de la base désirée dans le repère absolu:
    aT_B{2,i}(1:2,4) =  X_traj{1,2}(i,1:2);  % à partir de la traj de 4 à 8cm
    % Modele géometrique inverse de la base pour la config 2 ( les pattes 2,3 et 6):
    if i==1
    [q_calc_x{2,i}, aTi_Ex{tri1(1),i},aTi_Ex{tri1(2),i}, aTi_Ex{tri1(3),i}, ERRx{2,i}] = MGI_Base(aT_B{tri1(1),i}, aTi_Ex{tri1(1)}(1:3,4), aTi_Ex{tri1(2)}(1:3,4), aTi_Ex{tri1(3)}(1:3,4), tri1(1));
        else
    [q_calc_x{2,i}, aTi_Ex{tri1(1),i},aTi_Ex{tri1(2),i}, aTi_Ex{tri1(3),i}, ERRx{2,i}] = MGI_Base(aT_B{tri1(1),i}, aTi_Ex{tri1(1)}(1:3,4), aTi_Ex{tri1(2)}(1:3,4), aTi_Ex{tri1(3)}(1:3,4), tri1(1), ERRx{1,i-1}.Delta);
    end
    % Modele géometrique de la base pour la config 1 (les pattes 2,3 et 6):
    aT_B_calc{2,i} = MGD_Base(q_calc_x{2,i}, aTi_Ex{tri1(1),i}, aTi_Ex{tri1(2),i}, aTi_Ex{tri1(3),i}, tri1(1));
    for j = 1:6
        switch j
            case 1
                %q_stance_x{1,j}(i,1:3) =q_calc_x{1,i}(1:3); %q1 calculé pour bougé la base
                q_stance_x{2,j}(i,1:3) = q_trajf{2,2}(i,1:3);
            case 2
                %q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,1:3);
                q_stance_x{2,j}(i,1:3) = q_calc_x{2,i}(1:3);
            case 3
                %q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,4:6);  %q0(1,:);
                q_stance_x{2,j}(i,1:3) = q_calc_x{2,i}(4:6);  %q3 calculé pour bougé la base
            case 4
                q_stance_x{2,j}(i,1:3) = q_trajf{2,2}(i,4:6);  
                %q_stance_x{1,j}(i,1:3) =q_calc_x{1,i}(4:6); %q4 calculé pour bougé la base
            case 5
                %q_stance_x{1,j}(i,1:3) =q_calc_x{1,i}(7:9); %q5 calculé pour bougé la base
                q_stance_x{2,j}(i,1:3) = q_trajf{2,2}(i,7:9);
            case 6
                q_stance_x{2,j}(i,1:3) = q_calc_x{2,i}(7:9);  %q6 calculé pour bougé la base
                %q_stance_x{1,j}(i,1:3) = q_trajf{1,2}(i,7:9);
        end
    end
end
clc


qs=cell(6,1);
for i = 1:6
   
    switch i 
        case 1
            qs{i} = q_trajf{2,3}(end,1:3);
        case 2
            qs{i} = q_stance_x{2,i}(end,1:3);
        case 3
            qs{i} = q_stance_x{2,i}(end,1:3);
        case 4
            qs{i} = q_trajf{2,3}(end,4:6) ;
        case 5
            qs{i} = q_trajf{2,3}(end,7:9);
        case 6
            qs{i} = q_stance_x{2,i}(end,1:3);

        otherwise
            disp('erreur')
    end
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
else
qs=cell(6,1);
for i = 1:6
    switch i 
        case tri2(1)
            qs{i} = q_stance_x{1,i}(end,1:3);
        case tri1(1)
            qs{i} = q_trajf{1,3}(end,1:3);
        case tri1(2)
            qs{i} = q_trajf{1,3}(end,4:6);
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

end


    % Return struct with data
    data = struct();
    data.q_stance_x = q_stance_x;         % Full joint trajectories (6x1 cell)
    data.q_traj_z = q_trajf;             % Final joint angles after step
    data.base = aT_B_calc;        % Base poses during movement
    data.qs = qs;              %final pose 
    data.k = k;                %si k=1 prochain swing [2 3 6]
    data.tri1 = tri1;
    data.tri2 = tri2;
    data.q_trajf_lspb=q_trajf_lspb;
    data.X_traj = X_traj;

end


