function pz = mfc_params()
%MFC_PARAMS  MFC M8528-P2 (Smart Material Corp.): two patches bonded on the
%two faces of the root of beam 1 and connected in parallel.
pz = struct('Lp', 0.085, 'bp', 0.028, 'hp', 0.3e-3, 'Ep', 15.857e9, 'rho_p', 5440, ...
            'd31', -170e-12, 'Cp', 127e-9, 'L_total', 0.103, 'b_total', 0.031);
end
