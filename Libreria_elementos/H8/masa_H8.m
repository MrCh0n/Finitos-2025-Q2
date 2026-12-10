function [M] = masa_H8(nodos,p,lumped)
%Crea la matriz de masa de un H8 
%
%K = masa_H8(nodos, p, lumped)
%
% nodos es una lista (x, y) de los 8 nodos del elemento
% p es la densidad del elemento
% lumped devuelve la matriz completa si es 0 y la lumpeada si es otro
% numero
%
%poner los nodos como:
%    8-------7
%  / |     / |
% 5 ------6  |
% |  |    |  |
% |  4----|--3 
% | /     | / 
% 1 - - - 2 
%          z ^   y
% con ejes   | ↗
%             --> X

arguments (Input)
   nodos(8,3) {mustBeNumeric}
   p(1,1) {mustBeNumeric}
   lumped(1,1) {mustBeNumeric}
end
%% creo el isoparametrico
cant_puntos = 8;

x1 = [-1; 1; 1; -1; -1; 1; 1; -1];
y1 = [-1; -1; 1; 1; -1; -1; 1; 1];
z1 = [-1; -1; -1; -1; 1; 1; 1; 1];
A = [ones(cant_puntos,1) x1 y1 z1 x1.*y1 x1.*z1 y1.*z1 x1.*z1.*y1];
A=inv(A);

%% lumpeado
if lumped
    % Gauss
    [w, puntos, n] = gauss([2,2,2]);
    
    Vol = 0;
    for i = 1:n
        Nx = [0, 1, 0, 0, puntos(i,2), puntos(i,3), 0, puntos(i,2)*puntos(i,3)]*A;
        Ny = [0, 0, 1, 0, puntos(i,1), 0, puntos(i,3), puntos(i,3)*puntos(i,1)]*A;
        Nz = [0, 0, 0, 1, 0, puntos(i,1), puntos(i,2), puntos(i,2)*puntos(i,1)]*A;
    
        D = [Nx; Ny; Nz];
    
        J = D*nodos;
      
        mult = abs(det(J))*w(i);
            
        Vol = Vol + mult;
    end% i
    m = Vol*p/8;
    M = m*eye(3*cant_puntos);
    return
end


%% Gauss
[w, puntos, n] = gauss([2,2,2]);

M=0;
dir1 = 1:3:24;
dir2 = 2:3:24;
dir3 = 3:3:24;

for i = 1:n
    N = [1, puntos(i,1), puntos(i,2), puntos(i,3), puntos(i,1)*puntos(i,2), puntos(i,1)*puntos(i,3), puntos(i,2)*puntos(i,3),puntos(i,1)*puntos(i,2)*puntos(i,3)]*A;
    
    Nx = [0, 1, 0, 0, puntos(i,2), puntos(i,3), 0, puntos(i,2)*puntos(i,3)]*A;
    Ny = [0, 0, 1, 0, puntos(i,1), 0, puntos(i,3), puntos(i,3)*puntos(i,1)]*A;
    Nz = [0, 0, 0, 1, 0, puntos(i,1), puntos(i,2), puntos(i,2)*puntos(i,1)]*A;

    D = [Nx; Ny; Nz];

    J = D*nodos;
    
        Ns(dir1,1) = N;
        Ns(dir2,2) = N;
        Ns(dir3,3) = N;
  
        mult = abs(det(J))*w(i);
        Mmin = Ns*p*Ns';
        
        M = M + Mmin*mult;
end% i

end