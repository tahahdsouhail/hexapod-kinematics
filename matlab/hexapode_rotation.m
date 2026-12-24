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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

dt = 0.1; % le pas
t_z = 0:dt:0.3; % temps de monté et descente de la patte durant le swing  0.3
t_x = 0:dt:0.2;
N_pas = 1;
tol = 2;

total_angle  = 179;
angle_d = sign(total_angle)*10 ;
step_count = abs(floor(total_angle/angle_d))+1;

% angle = deg2rad(angle_d);
data{1} = rotate(aT_B0,q_init,angle_d,t_x,t_z,1);
for i = 2:step_count-1
    base_prev = data{i-1}.base{N_pas, end};
    q_prev = data{i-1}.qs;
    k_prev = data{i-1}.k;

    data{i} =rotate(base_prev,q_prev,angle_d,t_x,t_z,k_prev);
end

[theta, sgn] = tr2angvec(data{end}.base{1,end});
delta_a = total_angle - rad2deg(theta)*sgn(3); 


if delta_a >= tol || delta_a < -tol
    data{i+1} =rotate(data{end}.base{N_pas, end},data{end}.qs,delta_a,t_x,t_z,data{end}.k);
end
theta  = 45;
D_total = 0.3;
N_pas = 1;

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

animateWalk(data{:});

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
                    Leg(data.tri1(2)).animate(gait(data.q_traj_z{2,3}(:,4:6), i, 0, 0));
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


