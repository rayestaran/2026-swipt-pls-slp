function [E_theta,E_phi,E_x,E_y,E]=patchDiag(theta,phi);

lambda=1;

L=0.5*lambda;     % Patch length, freq control
W=0.5*lambda;     % Patch width, impedance control
k=2*pi/lambda;    % Wavenumber

E_theta=sin(k*W*sin(theta).*sin(phi)/2).*cos(k*L*sin(theta).*cos(phi)/2).*cos(phi)./(k*W*sin(theta).*sin(phi)/2);
E_phi=-sin(k*W*sin(theta).*sin(phi)/2).*cos(k*L*sin(theta).*cos(phi)/2).*cos(theta).*sin(phi)./(k*W*sin(theta).*sin(phi)/2);
            
indices=find(theta==0 | phi==0);
E_theta(indices)=cos(k*L*sin(theta(indices)).*cos(phi(indices))/2).*cos(phi(indices));
E_phi(indices)=-cos(k*L*sin(theta(indices)).*cos(phi(indices))/2).*cos(theta(indices)).*sin(phi(indices));
      
E_x=E_theta.*cos(theta).*cos(phi)-E_phi.*sin(phi);
E_y=E_theta.*cos(theta).*sin(phi)+E_phi.*cos(phi);
E=sqrt(E_theta.^2+E_phi.^2);