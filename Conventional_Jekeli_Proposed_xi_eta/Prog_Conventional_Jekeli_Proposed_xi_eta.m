clc
clear

load Points_phi_lam_h Points_phi_lam_h

No_points=Points_phi_lam_h(:,1);
phi_points=Points_phi_lam_h(:,2);
lam_points=Points_phi_lam_h(:,3);
h_points=Points_phi_lam_h(:,4);

% semi-major axis and semi-minor axis of the reference ellipsoid GRS80
a=6378137;
f=1/298.257222101;
b=a-a*f;

% Geocentric constant GRS80
GM=3986005*10^8;

% Angular velocity of the Earth GRS80
omega=7.292115*10^(-5);

% normalized spherical harmonic coefficient of second order GRS80
C2=-108263*10^(-8)/sqrt(5);

nmax=2190;

for i=1:length(No_points)
    
    i
    
    No=No_points(i);
    phi=phi_points(i);
    lam=lam_points(i);
    h=h_points(i);
    
    if phi>=(57+30/60) && phi<=(60+15/60)
        nmax=2065;
    end
    
    [xi_con,eta_con]=Conventional_xi_eta(phi,lam,h,a,b,GM,C2,omega,nmax);
    
    [xi_jek,eta_jek]=Jekeli_xi_eta(phi,lam,h,a,b,nmax);
    
    [xi_pro,eta_pro]=Proposed_xi_eta(phi,lam,h,a,b,nmax);
    
    Conventional_Jekeli_Proposed_xi_eta(i,:)=[No phi lam h xi_con eta_con xi_jek eta_jek xi_pro eta_pro];
    
end

min_xi_con=min(Conventional_Jekeli_Proposed_xi_eta(:,5))
max_xi_con=max(Conventional_Jekeli_Proposed_xi_eta(:,5))
mean_xi_con=mean(Conventional_Jekeli_Proposed_xi_eta(:,5))
std_xi_con=std(Conventional_Jekeli_Proposed_xi_eta(:,5))
rms_xi_con=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,5).^2))

min_eta_con=min(Conventional_Jekeli_Proposed_xi_eta(:,6))
max_eta_con=max(Conventional_Jekeli_Proposed_xi_eta(:,6))
mean_eta_con=mean(Conventional_Jekeli_Proposed_xi_eta(:,6))
std_eta_con=std(Conventional_Jekeli_Proposed_xi_eta(:,6))
rms_eta_con=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,6).^2))

min_xi_jek=min(Conventional_Jekeli_Proposed_xi_eta(:,7))
max_xi_jek=max(Conventional_Jekeli_Proposed_xi_eta(:,7))
mean_xi_jek=mean(Conventional_Jekeli_Proposed_xi_eta(:,7))
std_xi_jek=std(Conventional_Jekeli_Proposed_xi_eta(:,7))
rms_xi_jek=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,7).^2))

min_eta_jek=min(Conventional_Jekeli_Proposed_xi_eta(:,8))
max_eta_jek=max(Conventional_Jekeli_Proposed_xi_eta(:,8))
mean_eta_jek=mean(Conventional_Jekeli_Proposed_xi_eta(:,8))
std_eta_jek=std(Conventional_Jekeli_Proposed_xi_eta(:,8))
rms_eta_jek=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,8).^2))

min_xi_pro=min(Conventional_Jekeli_Proposed_xi_eta(:,9))
max_xi_pro=max(Conventional_Jekeli_Proposed_xi_eta(:,9))
mean_xi_pro=mean(Conventional_Jekeli_Proposed_xi_eta(:,9))
std_xi_pro=std(Conventional_Jekeli_Proposed_xi_eta(:,9))
rms_xi_pro=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,9).^2))

min_eta_pro=min(Conventional_Jekeli_Proposed_xi_eta(:,10))
max_eta_pro=max(Conventional_Jekeli_Proposed_xi_eta(:,10))
mean_eta_pro=mean(Conventional_Jekeli_Proposed_xi_eta(:,10))
std_eta_pro=std(Conventional_Jekeli_Proposed_xi_eta(:,10))
rms_eta_pro=sqrt(mean(Conventional_Jekeli_Proposed_xi_eta(:,10).^2))

min_dxi_jek_con=min(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,5))*1000
max_dxi_jek_con=max(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,5))*1000
mean_dxi_jek_con=mean(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,5))*1000
std_dxi_jek_con=std(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,5))*1000
rms_dxi_jek_con=sqrt(mean((Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,5)).^2))*1000

min_deta_jek_con=min(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,6))*1000
max_deta_jek_con=max(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,6))*1000
mean_deta_jek_con=mean(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,6))*1000
std_deta_jek_con=std(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,6))*1000
rms_deta_jek_con=sqrt(mean((Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,6)).^2))*1000

min_dxi_jek_pro=min(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,9))*1000
max_dxi_jek_pro=max(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,9))*1000
mean_dxi_jek_pro=mean(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,9))*1000
std_dxi_jek_pro=std(Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,9))*1000
rms_dxi_jek_pro=sqrt(mean((Conventional_Jekeli_Proposed_xi_eta(:,7)-Conventional_Jekeli_Proposed_xi_eta(:,9)).^2))*1000

min_deta_jek_pro=min(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,10))*1000
max_deta_jek_pro=max(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,10))*1000
mean_deta_jek_pro=mean(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,10))*1000
std_deta_jek_pro=std(Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,10))*1000
rms_deta_jek_pro=sqrt(mean((Conventional_Jekeli_Proposed_xi_eta(:,8)-Conventional_Jekeli_Proposed_xi_eta(:,10)).^2))*1000

save Conventional_Jekeli_Proposed_xi_eta Conventional_Jekeli_Proposed_xi_eta
