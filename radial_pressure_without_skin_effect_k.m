 clear
 clc
 k = 2e-13; %[m^2]
 phi = 0.12; %[-]
 B_p_pressure = 13.79e6; %[Pa]
 P_initial = 34.475e6; %[Pa]
 S_o = 0.87; %[-]
 S_w = 0.13; %[-]
 B_o = 1.25; %[-]
 C_w = 4.351e-10; %[1/Pa]
 C_r = 7.252e-10; %[1/Pa]
 C_t = C_w + C_r; %[1/Pa]
 mi = 5e-3; %[Pa*s]
 P_bottomhole = 0.7 * P_initial; %[Pa]
 r_well = 0.127; %[m]
 h_well_reservoir = 80; %[m]
 r_e = sqrt((1200^2)/pi); %[m]
 Volume_phi = 1.445e7; %[m^3]
 Volume_phi_oil = Volume_phi * S_o; %[m^3]
 %Rozwiazanie rownania radialnego spadku cisnienia dP P(r,t) met. FDM (Implicit (jawne - loop) timestep "do tylu" dla stabilnosci);
 %Jako fajny dodatek - dyskretyzacja tego PDE-oryginalnie z szeregu Taylora;
 P_wf = 24e6;%warunek brzegowy Dirichleta-do tego cisnienia (bubblepoint pressure) beda  prowadzone obliczenia;
 A = 1.44e6;%powierzchnia zloza [m^2];
 %rozdzielczosc siatki (gridu);
 Nr = 100; %grid promieni;
 Nt = 300; %grid timestepow;
 t_max = 3e7;%max timestep;
 dr = (r_e - r_well)/(Nr-1);%dyskretyzacja promienia;
 dt = t_max / Nt;%dyskretyzacja timestepu;
 r = linspace(r_well, r_e, Nr)';%100 rownomiernie rozlozonych wektorow miedzy r_well a 
r_e;
 P = P_initial * ones(Nr, 1);% dP zalezne od wzrostu r;
 D = k / (phi * mi * C_t);%stale osrodka i plynu;
 %Utworzenie macierzy do rozwiazania ukladu zdyskretyzowanych rownan
 %liniowych (wynikiem dyskretyzacji PDE jest uklad rownan liniowych);
 A_mat = zeros(Nr, Nr);
 for i = 2:Nr-1 %wspolrzedna przestrzenna - i;
 ri = r(i);
 alpha1 = D * dt / (2*dr^2) - D * dt / (4*dr*ri);
 alpha2 = 1 + D * dt / dr^2;
 alpha3 = D * dt / (2*dr^2) + D * dt / (4*dr*ri);
 A_mat(i, i-1) = -alpha1;
 A_mat(i, i)   = alpha2;
 A_mat(i, i+1) = -alpha3;
 end
 A_mat(1,:) = 0; A_mat(1,1) = 1;
 A_mat(end,end-1) = -1; A_mat(end,end) = 1;
 
%spadek cisnienia w czasie;
 
P_all = zeros(Nr, Nt);
 P_all(:,1) = P;
 
for n = 2:Nt % timestep - n;
    RHS = P;
    RHS(1) = P_wf;
    RHS(end) = 0;
    P = A_mat \ RHS;
    P_all(:,n) = P;
 end
 
%wykres gif:
 
figure('Color','w');
 filename = 'pressure_diffusion.gif';
 
for n = 1:10:Nt
    plot(r, P_all(:,n)/1e6, 'b-', 'LineWidth', 2);
    xlabel('r [m]', 'FontWeight','bold');
    ylabel('P [MPa]', 'FontWeight','bold');
    title(sprintf('Radial Pressure Profile  t = %.1f days', n*dt/86400), 'FontWeight','bold');
    ylim([P_wf/1e6 - 1, P_initial/1e6 + 1]);
    grid on;
    set(gca, 'FontSize', 11);
    
    frame = getframe(gcf);
    im = frame2im(frame);
    [imind, cm] = rgb2ind(im, 256);
    
    if n == 1
        imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.1);
    else
        imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
    end
 end
 
