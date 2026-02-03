function [H,fx] = prop_RS_channel(res, L,freq, z)
%     """Compute diffracted field with the Rayleigh-Sommerfeld propagation using
%     the transfer function.
% 
%     Parameters
%     ----------
%     u1: 
%         2D field in source plane
%     L : float
%         Length and Width of system (transverse direction)
%     wlen : 
%         wavelength
%     z : 
%         z_res, unit resolution over which field is propagated

%     Returns
%     -------
%     numpy.array
%         The propagated complex field at location z (relative to source plane)
%     ""

    dx = L/res;  % dx -> y_res, the unit resulotion on Y
    c =  physconst('LightSpeed');
    wlen = c./freq;
    k = (2*pi)/wlen; % calculate k - wavenumber
    
    % Define frequency domain
    M = res;  % res is the resolution in the transverse direction
    fx=((1/(dx))*((-(M-1)/2:(M-1)/2)/(M-1))).';
    % Convolution kernel in frequency domain (is derived from the RS integral formula)
    H = exp(1i*k*z.*sqrt(1-(wlen.*fx).^2));

    % H is a convolution kernel in the frequency domain, as it represents 
    % the propagation effects of the wave according to the Rayleigh-Sommerfeld integral. 
    % H describes how different frequency components of the input field contribute to 
    % the output field at a distance z. H can be considered a function of spatial frequency, 
    % which can be denoted as H(fx) or H(x)
end