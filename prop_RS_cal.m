function u2 = prop_RS_cal(u1, H)
%     Compute diffracted field with the Rayleigh-Sommerfeld propagation
%     using the transfer function.
    U1 = fftshift(fft(u1));
    U2 = H.*U1;
    u2 = ifft(ifftshift(U2));
end


%% This function takes an input wave field u1 and a transfer function H, 
%% computes the Fourier transform of the input field, 
%% applies the transfer function in the frequency domain, 
%% and then transforms the result back to the spatial domain