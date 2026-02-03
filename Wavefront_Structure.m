%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Determines the initial complex envelope (tr) based on the beam type:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tr = Wavefront_Structure(Beamtype,focal,Y,lambda,W0,varargin)
    if(~isempty(varargin))
        varargin = varargin{1};
    end
    space = " ";
    %% Beam Transfer Function
    if(strcmp(Beamtype,'Bessel'))
        k = 2*pi/lambda;
        alpha = varargin{1};
        tr = exp(-1i*k*abs(Y)*sind(alpha));
%         Zmax = W0/2*tand(alpha);
%         disp(strcat('Zmax = ', num2str(Zmax)))
    elseif(strcmp(Beamtype,'Gaussian'))
        tr = ones(size(Y));
    elseif(strcmp(Beamtype,'Gaussian_BFocusing'))
        tr = ones(size(Y));
    elseif(strcmp(Beamtype,'Airy'))
        %% cubic phase is parameterised by the curvature coefficient B
        b = varargin{1};
        c_ = (2*pi*b)^3; 
        cubic = (1/3)*c_*(Y.^3); 
        tr = exp(1i*(cubic));
        % Explanation: When Beamtype is 'Airy', it calculates a complex exponential
        % based on a cubic function of the input variable Y. This represents the phase 
        % front of an Airy beam, which is characterized by its unique diffraction pattern.
    end

   %% Aperture Selection
   y0 = 0;
   aperture = aperture1D(Y,W0,y0);  
   tr = tr.*aperture;
end