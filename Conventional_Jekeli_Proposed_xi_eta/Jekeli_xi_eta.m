% This function computes the components of the Helmert deflection of the
% vertical using Jekeli's exact method

% Inputs
% phi: Geodetic latitude in degrees -90<=phi<=90
% lam: Geodetic longitude in degrees 0<=lam<360
% h: Geodetic height in meters
% a: Semi-major axis of the reference ellipsoid in meters, for GRS80 a=6378137
% b: Semi-minor axis of the reference ellipsoid in meters, for GRS80 b=6356752.3141
% nmax: Maximum degree of expansion

% Outputs
% xi: north-south component of the Helmert deflection of the vertical in
% arc-seconds
% eta: east-west component of the Helmert deflection of the vertical in
% arc-seconds

function [xi,eta]=Jekeli_xi_eta(phi,lam,h,a,b,nmax)

[g_phis,g_lams,g_r,g]=Gravity(phi,lam,h,a,b,nmax);

vec_g_spherical=[-g_phis;g_lams;g_r];

[X,Y,Z]=philamh_XYZ(phi,lam,h,a,b);
[phis,lams,r]=XYZ_phislamsr(X,Y,Z);

phi=phi*pi/180;
lam=lam*pi/180;

phis=phis*pi/180;
lams=lams*pi/180;

sai=pi/2-phi;
teta=pi/2-phis;

G=[cos(sai-teta) 0 -sin(sai-teta);
    0 1 0;
    sin(sai-teta) 0 cos(sai-teta)];

vec_g_geodetic=G*vec_g_spherical;

xi=atan(vec_g_geodetic(1)/-vec_g_geodetic(3));
eta=atan(-vec_g_geodetic(2)/-vec_g_geodetic(3));

eta=eta*180/pi*3600;
xi=xi*180/pi*3600;
