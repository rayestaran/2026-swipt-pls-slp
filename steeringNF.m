function g=steeringNF(pos_elements,pos_measurement,AntennaType)
%
% function g=steeringNF(pos_elements,pos_measurement,AntennaType)
%
% inputs:
%   pos_elements            Array elements [x y z] in wavelengths
%                           Each row = 3 coordenates
%   pos_measurement         Position coordinates where the field is calculated
%                           Each row = 3 coordenates
%   AntennaType (optional)
%   'isotropica'(isotropic, default),'parche-total' (patch)
% outputs:
%   g                       Steering/Channel matrix
%                           Distribution: pos_elements x pos_measurement
%                           field = g * weigths applied to the array

if nargin<3
    AntennaType='isotropica'
end

for pos_medida=1:size(pos_measurement,1)
    for pos_elem=1:size(pos_elements,1)
        x_elem=pos_elements(pos_elem,1);
        y_elem=pos_elements(pos_elem,2);
        z_elem=pos_elements(pos_elem,3);
        x_medi=pos_measurement(pos_medida,1);
        y_medi=pos_measurement(pos_medida,2);
        z_medi=pos_measurement(pos_medida,3);
        
        x=x_medi-x_elem;
        y=y_medi-y_elem;
        z=z_medi-z_elem;
        r=sqrt((x)^2+(y)^2+(z)^2);
        theta=acos(z/r);
        phi=atan(y/x);
        switch AntennaType
            case 'parche-total'
                [aux,aux2,aux3,aux4,e]=patchDiag(theta,phi);
            otherwise
                e=1;
        end

        g(pos_medida,pos_elem)=e*exp(-j*2*pi*r)/r;       
        
    end
end