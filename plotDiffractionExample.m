% plotDiffractionExample
% ├─ Grid_Creation
% ├─ Source_Gen
% ├─ prop_RS_channel
% ├─ RX_pos
% ├─ OB
% └─ BeamPropagation1D
%     ├─ Wavefront_Structure
%     │   └─ aperture1D (applies aperture window)
%     ├─ Steering_Weight
%     │   ├─ FocusedSteeringVector
%     │   └─ (uses steervec when Beamtype is Gaussian/Bessel)
%     └─ prop_RS_cal (inside loop)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define scenario parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
zmin = 0.001;
zmax = 0.5;
z_length = 500;
freq = 120;
W0 = 200; % in mm

Beamtype = 'Airy';
% Beamtype = 'Gaussian_BFocusing';

Y_bound = 2; % in m
Y_view = 0.25; % in m
OBA = true;
E0 = 1;

M_par = [0.13, 0.005, 0.02, 0.05]; % Blockage Information
RX_par = [0.28, 0.008, 1e-5, 0.025]; % Receiver Information
focal_BF = sqrt((RX_par(1))^2 + (RX_par(2))^2);
steering_BF = atand(RX_par(2)/RX_par(1));

%% Airy Beam Parameters(Fig. S2), curvature/focal length/steering angle
B = 6.7507; 
if(strcmp(Beamtype,'Airy'))
    disp(strcat("Curvature = ", num2str(B)));
end
focal = 0.1;
steering_angle = 18;

RX_info = [RX_par(2), RX_par(1), RX_par(3), RX_par(4)]; % [location(Y,Z), width, height]
freq = freq*1e9;
%% build the z–grid (Z) and transverse grid (Y) and return the physical length L and resolution res
[L,Y,Z,res] = Grid_Creation(freq,zmin,zmax,z_length,Y_bound);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Generate the initial source field across the aperture (E)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
E = Source_Gen(Beamtype,'Planar',E0,res,zmin,W0,Y); % generates an electric field distribution

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute the RS transfer function H
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
z_res = abs(Z(2) - Z(1)); 
H = prop_RS_channel(res, L, freq, z_res);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% convert the receiver/blocker geometry into grid indices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
RX_idx = RX_pos(RX_info,Y,Z);

if(OBA)
    M = OB(Z,Y,M_par(1),M_par(2),M_par(3),M_par(4));
else
    M = ones(res,z_length);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Beam propagation along Z
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% E: Airy beam E-field distribution, E_tx(x,y,0), the initial E-field.
% W0: minimum beam width.
% M: 0/1 matrix to define the exclusion (that's the blockage).
% H: H(fx), convolution kernel in frequency domain, represents propagated complex E-field
%    according to RS integral.
% Y: the transverse coordinates for RX grid.
% Z: the propagation direction coordinates for RX grid.
% RX_idx: the receiver's location and dimensions (width, height) on RX grid
E_matrix = BeamPropagation1D(Beamtype,steering_angle,E,W0,M,H,freq,Y,Z,focal,RX_idx,B);
% E_matrix: the electric field values at different points along the propagation path.



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure
surface(Z,Y,abs(E_matrix).^2)
shading interp
colorbar
xlim([0, 0.5])
xticks(0:0.1:0.5)
colormap(hot)
% title('Propagation Profile (E-Field Power)')
ylabel('Transverse [m]')
xlabel('Propagation [m]')
ylim([-Y_view Y_view])
caxis([0 10])
colorbar off
grid off
axis square;
% axis off
hold on
set(gca,'Linewidth',2,'Fontname','Calibri','FontSize',18);

%% plot RX based on the location(Y,Z)
plot3(RX_par(1), RX_par(2), 1e10, 'square', 'MarkerSize', 18, 'MarkerFaceColor', 'w', 'LineWidth', 4)

if OBA == true
    x = [M_par(1) + M_par(3)/2, M_par(1) - M_par(3)/2, M_par(1) - M_par(3)/2, M_par(1) + M_par(3)/2, M_par(1) + M_par(3)/2];
    y = [M_par(2) - M_par(4)/2, M_par(2) - M_par(4)/2, M_par(2) + M_par(4)/2, M_par(2) + M_par(4)/2, M_par(2) - M_par(4)/2];
    plot3(x, y, [1e10, 1e10, 1e10, 1e10, 1e10], 'w', 'LineWidth', 3)
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Calculate received power (relative)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Inputs: E_matrix (Ny x Nz), Y (Ny x 1), Z (1 x Nz), RX_idx = [y1 y2 z1 z2]

y1 = RX_idx(1);  y2 = RX_idx(2);
z1 = RX_idx(3);  z2 = RX_idx(4);

dy = abs(Y(2) - Y(1));
dz = abs(Z(2) - Z(1));

E_rx = E_matrix(y1:y2, z1:z2);

P_rx = sum(abs(E_rx).^2, 'all') * dy * dz;   % "power-like" metric (relative unless calibrated)
P_rx_dB = 10*log10(P_rx + eps);

fprintf('P_rx = %.4e (linear), %.2f dB\n', P_rx, P_rx_dB);

