function pos_elements=calculaposicioneselementos(Nx,Ny,Nz,dx,dy,dz);

% function posiciones_elementos=calculaposicioneselementos(Nx,Ny,Nz,dx,dy,dz);
%
% Inputs:
%   Nx,Ny,Nz        Number of elements over each dimension
%   dx,dy,dz        Interelement distance (wavelengths)
% Outputs:
%   pos_elements    Locations [x y z] in wavelengths, each row corresponds
%                   to each array element

x0=-((Nx-1)*dx/2); 
y0=-((Ny-1)*dy/2); 
z0=-((Nz-1)*dz/2); 
elemx=x0+dx*(0:Nx-1);
elemy=y0+dy*(0:Ny-1);
elemz=z0+dz*(0:Nz-1);
pos_elements=[];
for nx=elemx
    for ny=elemy
        for nz=elemz
            pos_elements=[pos_elements; nx ny nz];
        end
    end
end
