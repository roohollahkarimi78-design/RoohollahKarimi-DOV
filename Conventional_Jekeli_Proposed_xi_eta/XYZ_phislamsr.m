% This function converts Cartesian coordinates to spherical coordinates

% Inputs
% X: X-component of Cartesian coordinates in meters
% Y: Y-component of Cartesian coordinates in meters
% Z: Z-component of Cartesian coordinates in meters

% Outputs
% phis: Spherical latitude in degrees
% lams: Spherical longitude in degrees
% r: Spherical radius in meters

function [phis,lams,r]=XYZ_phislamsr(X,Y,Z)

% Computing lam_spherical from Cartesian coordinates
lams=2*atan(Y/(X+sqrt(X^2+Y^2)));

if lams<0
    lams=lams+2*pi;
end

% Computing r from Cartesian coordinates
r=sqrt(X^2+Y^2+Z^2);

% Computing phi_spherical from Cartesian coordinates
phis=asin(Z/r);

phis=phis*180/pi;
lams=lams*180/pi;

