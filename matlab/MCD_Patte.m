function [dX, J] = MCD_Patte(Q, dQ,n, parametres)
%% Ce programme permet de calculer le modèle cinématique direct d'une patte
% n = numéro de la patte de 1 à 6
% Q = [q1 q2 q3] vecteur des variables articulaires de la patte
% dQ =[dq1 dq2 dq3] vecteur des vitesse des variable articulaires de la patte
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.
% dX = retourne un vecteur (6x1) des viteses de la patte Vx, Vy Vz et
% vitesse de rotation de la patte Wx, Wy, Wz dans le repère initale 
% de la base.
% J = retourne une matrice 6x3 représentant la jacobienne de la patte dans
% le repère de la base.



% fonction utiles et rapides :
LeLambda = @(t) (-1)^t;

%Les paramêtres du robot en (m)%

if nargin < 4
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

%% Calcul de ma matrice Jacobienne de l'effecteur dans la base
J(1,1) = - LeLambda(n)*C1*(l1 + l2*C2 + l3*C23) - r2*S1;
J(1,2) = LeLambda(n)*S1*(l3*S23+ l2*S2);
J(1,3) =  l3*LeLambda(n)*S23*S1;

J(2,1) =  - LeLambda(n)*S1*(l1 + l2*C2 + l3*C23) + r2*C1;
J(2,2) = -LeLambda(n)*C1*(l3*S23 + l2*S2);
J(2,3) =  -l3*LeLambda(n)*S23*C1 ; 

J(3,1) = 0;
J(3,2) = LeLambda(n)*(l2*C2 + l3*C23 );
J(3,3) = l3*LeLambda(n)*C23 ;

J(4,1) = 0;
J(4,2) = C1;
J(4,3) = C1;

J(5,1) = 0;
J(5,2) = S1;
J(5,3) = S1;

J(6,1) = 1;
J(6,2) = 0;
J(6,3) = 0;
%% Calcul de dX :
dX = J* dQ';

end
