function [dQ, det_J] = MCI_Patte(Q, dX,n, parametres)
%% Ce programme permet de calculer le modèle cinématique inverse d'une patte
% n = numéro de la patte de 1 à 6
% Q = [q1 q2 q3] vecteur des variables articulaires de la patte
% dX = vecteur (6x1) des viteses de la patte Vx, Vy Vz et
% vitesse de rotation de la patte Wx, Wy, Wz dans le repère initale 
% de la base.
% parametres: structure contenant les différents parametres du robot avec
% les différentes distances en cas de robots ou distances changés.

% dQ = retourne un vecteur (1x3) [dq1 dq2 dq3] vecteur des vitesse des 
% variable articulaires de la patte
% det_J = retourne le determinant de la matrice J'*J permettant de calculer
% la pseudo-inverse de la Jacobienne J.



dQ = [0 0 0];
if nargin < 4
    [dX_inutile, J] = MCD_Patte(Q, dQ,n);
else
    [dX_inutile, J] = MCD_Patte(Q, dQ,n, parametres);
end
det_J = det(J' *J);
dQ = (J \ dX)' ;

end