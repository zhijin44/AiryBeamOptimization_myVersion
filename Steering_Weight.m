%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Applies a steering vector to the initial transfer function (tr)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tr = Steering_Weight(freq,tr,Y,W0,dy,steering_angle,Beamtype,focal)
    [~,Array_up] = min(abs((Y - W0/2)));
    [~,Array_down] = min(abs((Y - (-W0/2))));
    %% Focused or airy beams
    if(~strcmp(Beamtype,"Gaussian") && ~strcmp(Beamtype,"Bessel"))
        %% the Airy and focused beams share the same steering/focusing vector
        disp(strcat("Steering Angle = ", num2str(steering_angle)))
        disp(strcat("Focal = ", num2str(focal)))
        array_res = abs(Array_down - Array_up);
        W = FocusedSteeringVector(freq,steering_angle,dy,array_res+1,focal);
    % Gaussian or Bessel beams
    elseif(strcmp(Beamtype,"Gaussian") || strcmp(Beamtype,"Bessel"))
        c =  physconst('LightSpeed');
        lambda = c./freq;
        W = steervec(Y(Array_down:Array_up)'/lambda,[steering_angle;0]);
    end
    tr(Array_down:Array_up) = tr(Array_down:Array_up).*W;
end