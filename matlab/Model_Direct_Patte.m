function [T] = Model_Direct_Patte(Q , n, parametres)
%% Ce programme permet de calculer le modèle direct d'une patte
% n = numéro de la patte de 1 à 6
% Q = [q1 q2 q3] vecteur des variables articulaires de la patte
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.
% T = retourne une matrice matrice de transofrmation homogène 4x4 du MGD de
% de la base à l'effecteur



% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;
LeH = @(u) ((-1)^u -2*u+7)/4;
%Les paramêtres du robot en (m)%

if nargin < 3
    body_length = 0.19;
    body_width = 0.15;
    l1 = 0.055635; l2 = 0.07; l3 = 0.1148;
    r1 = 0.0047; r2 = 0.0051;
    d3 = 0.006;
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
S1 = sin(Q(1));
C1 = cos(Q(1));
S2 = sin(Q(2));
C2 = cos(Q(2));
S23 = sin(Q(2) + Q(3));
C23 = cos(Q(2) + Q(3));

%% Calcul de ma matrice de transformation homogène de la base vers l'effecteur
T(1,1) = C1;
T(1,2) = -S1*C23;
T(1,3) = S1*S23;
T(1,4) = -LeLambda(n)*(l3*S1*C23 + S1*(l1+C2*l2)-r2*C1*LeLambda(n)) + d1*LeH(n);

T(2,1) = S1;
T(2,2) = C1*C23;
T(2,3) = -C1*S23;
T(2,4) = LeLambda(n)*(l3*C1*C23 + C1*(l1+C2*l2)+r2*S1*LeLambda(n)) + d2*LeLambda(n);

T(3,1) = 0;
T(3,2) = S23;
T(3,3) = C23;
T(3,4) = l3*S23*LeLambda(n)+ l2*LeLambda(n)*S2+ r1 + d3;

T(4,1) = 0;
T(4,2) = 0;
T(4,3) = 0;
T(4,4) = 1;


end

