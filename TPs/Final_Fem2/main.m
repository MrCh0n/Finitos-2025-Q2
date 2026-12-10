% Main del Final Finitos

clc
clear all
close all
addpath(genpath("C:\Users\franc\OneDrive - ITBA\ITBA\ITBA\9no Cuatrimestre\FEM\Codigos Matlab\Chon\Finitos-2025-Q2\Libreria_elementos"))

%% Datos del problema
E1 = 1e7; %psi
v1 = 0.3;
rho1 = 0.09882; %lbs/in3

G2 = 130; %psi
nu2 = 0.5;
v2 = 0.49;
rho2 = 0.03609; %lbs/in3

t1 = 0.03; %in
t2 = 0.01; %in
L = 12; %in
W = 13.699; %in

divX = 2; %cant de elementos en X
divY = 3; %cant de elementos en Y


%% Malla
bordes = [0 0; L 0;L W;0 W];
[nodos1,elems1] = mallador_final(bordes,divX,divY,t1); %Capa inferior
[nodos3,elems3] = mallador_final(bordes,divX,divY,t1+t2); %Capa superior

%renumerar nodos superiores
nnod1 = size(nodos1,1);
elems3 = elems3 + nnod1; 

%Elementos H8
elems2 = [elems1 elems3];

%Juntar elementos y nodos 
nodos = [nodos1;nodos3];
elems = [elems1;elems3];

% %draw_Mesh(elems,nodos, 'NodeLabel',true,'ElementLabel',true,'Type','Q4','Color','b')
% %hold on
% %draw_Mesh(elems2,nodos,'ElementLabel',true,'Type','Q4','Color','b')
dofselem = 5; %por los elementos de mindlin
%podria hacer un elemento cascara que sea plano con 5dofs en vez de 6

nnod = size(nodos,1); %cant nodos
ndof = dofselem*nnod;
nelem1 = size(elems1,1); %cant elementos

dofs = reshape(1:ndof,dofselem,[])';

%% Matriz de rigidez

K = zeros(ndof);
M = zeros(ndof);

% Placa 1: inferior (falta agregar O)
for i=1:nelem1    
    nodoid = elems1(i,:);

    dir = dofs(nodoid,:);
    dir = reshape(dir', 1, []); %para que sea un vector leyendo primero columnas
    
    Kel = crearK_shellMQ4_sinRotacion(nodos(nodoid,:),E1,v1,t1);

    K(dir,dir)=K(dir,dir) + Kel;
end
figure()
spy(K)

% Placa 3: superior (falta agregar O)
for i=1:nelem1    
    nodoid = elems3(i,:);

    dir = dofs(nodoid,:);
    dir = reshape(dir', 1, []); %para que sea un vector leyendo primero columnas
    
    Kel = crearK_shellMQ4_sinRotacion(nodos(nodoid,:),E1,v1,t1);

    K(dir,dir)=K(dir,dir) + Kel;
end
figure()
spy(K)


% Placa 2: viscoelastica
C2 = zeros(6);
C2(4:6,4:6) = [G2 0 0;
              0 G2 0;
              0 0 G2];

for i=1:nelem1    
    nodoid = elems2(i,:);

    dir = dofs(nodoid,1:3); %solo las traslaciones
    dir = reshape(dir', 1, []); %para que sea un vector leyendo primero columnas
    
    Kel = crearK_H8(nodos(nodoid,:),C2);
    Mel = masa_H8(nodos(nodoid,:),rho2,0);

    K(dir,dir)=K(dir,dir) + Kel;
    M(dir,dir)=M(dir,dir) + Mel;
end
figure()
spy(K)


%% Condiciones de borde
free = true(ndof,1);

abajo = abs(nodos(:,3)-t1)<1e-6;

borde_1 = abs(nodos(:,1)) <1e-6;
borde_2 = abs(nodos(:,2)) <1e-6;
borde_3 = abs(nodos(:,1) - L) <1e-6;
borde_4 = abs(nodos(:,2) - W) <1e-6;

borde_1_abajo = abajo & borde_1;
borde_2_abajo = abajo & borde_2;
borde_3_abajo = abajo & borde_3;
borde_4_abajo = abajo & borde_4;

borde_abajo = borde_1_abajo | borde_2_abajo | borde_3_abajo | borde_4_abajo;

% Simplemente apoyado
dofs2fix = [dofs(borde_abajo,1:3)];

