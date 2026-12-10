function [Mp] = masa_shellMQ4_sinRotacion(nodos, p, t, lumped, offset)
%Crea la matriz de masa local de una cascara Mindlin Q4 (sin rotar a global)
%
%Mp = masa_shellMQ4_sinRotacion(nodos, p, t, lumped, offset)
%
% nodos es una lista (x, y, z) de los 4 nodos del elemento
% p es la densidad del elemento
% t el espesor
% lumped devuelve la matriz completa si es 0 y la lumpeada (HRZ) si es otro
% numero
% offset (opcional): posicion de la superficie de referencia:
%        'mid' (default, plano medio: z en [-t/2, t/2])
%        'bot' (cara inferior: z en [0, t])
%        'top' (cara superior: z en [-t, 0])
%        o un valor numerico 'e' de excentricidad (z en [e - t/2, e + t/2])
%
%Orden de DOFs locales por nodo: [u, v, w, theta_x, theta_y]
%
%poner los nodos como:
% 4 - - - 3
% |       |
% |       |
% |       |
% 1 - - - 2

arguments (Input)
   nodos(4,3) {mustBeNumeric}
   p(1,1) {mustBeNumeric}
   t(1,1) {mustBeNumeric}
   lumped(1,1) {mustBeNumeric} = 0
   offset = 'mid'
end

cant = 4; % cant de nodos x elem

%% Matriz de rotacion 
v1 = (nodos(2,:) - nodos(1,:)) / norm(nodos(2,:) - nodos(1,:));
v3 = cross(v1, (nodos(4,:) - nodos(1,:)));
v3 = v3 / norm(v3);
v2 = cross(v3, v1);

R = [v1; v2; v3]; % v1 es vector fila

%% Rotar nodos al plano local
nodosp = (R * nodos')';
xy = nodosp(:, 1:2); % desprecio zp

%% Matriz de inercia seccional m (integrada en el espesor t)
if ischar(offset) || isstring(offset)
    switch lower(char(offset))
        case 'mid'
            e = 0;
        case 'bot'
            e = t/2;
        case 'top'
            e = -t/2;
        otherwise
            error('Offset no valido. Use ''mid'', ''bot'', ''top'' o un numero.');
    end
else
    e = offset;
end

I0 = p * t;
I1 = p * t * e;
I2 = p * (t^3 / 12 + t * e^2);

% Cinematica local: u = u0 + z*theta_y ; v = v0 - z*theta_x ; w = w0
m_sec = [I0,   0,  0,   0,  I1;
          0,  I0,  0, -I1,   0;
          0,   0, I0,   0,   0;
          0, -I1,  0,  I2,   0;
         I1,   0,  0,   0,  I2];

%% Isoparametrico Q4
x1 = [-1;  1; 1; -1];
y1 = [-1; -1; 1;  1];
A = [ones(cant,1) x1 y1 x1.*y1];
A = inv(A);

%% Gauss (2x2 en el plano)
[w, puntos, n] = gauss([2,2]);

Mp = zeros(5*cant);
Ns = zeros(5*cant, 5);

dir1 = 1:5:20; % u
dir2 = 2:5:20; % v
dir3 = 3:5:20; % w
dir4 = 4:5:20; % theta_x
dir5 = 5:5:20; % theta_y

Area = 0;
for i = 1:n
    N  = [1, puntos(i,1), puntos(i,2), puntos(i,1)*puntos(i,2)] * A;
    Nx = [0, 1, 0, puntos(i,2)] * A;
    Ny = [0, 0, 1, puntos(i,1)] * A;

    D = [Nx; Ny];
    J = D * xy;

    Ns(dir1, 1) = N;
    Ns(dir2, 2) = N;
    Ns(dir3, 3) = N;
    Ns(dir4, 4) = N;
    Ns(dir5, 5) = N;

    mult = abs(det(J)) * w(i);
    Area = Area + mult;

    Mmin = Ns * m_sec * Ns';
    Mp = Mp + Mmin * mult;
end % i

%% Lumpeado (Metodo diagonal HRZ)
if lumped
    diag_M = diag(Mp);
    M_lumped = zeros(5*cant, 1);

    % Masa traslacional total
    M_tot = I0 * Area;
    for d = 1:3
        idx = d:5:20;
        M_lumped(idx) = diag_M(idx) * (M_tot / sum(diag_M(idx)));
    end

    % Inercia rotatoria total
    I_tot = I2 * Area;
    for d = 4:5
        idx = d:5:20;
        M_lumped(idx) = diag_M(idx) * (I_tot / sum(diag_M(idx)));
    end

    Mp = diag(M_lumped);
end

end