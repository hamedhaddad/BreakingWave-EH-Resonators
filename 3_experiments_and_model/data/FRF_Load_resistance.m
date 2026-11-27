clear all 
clc
close all
% Plotting H data
fprintf('Choose which resistance value from the list below:\n');
fprintf('1 - R = 10 Ohm\n');
fprintf('2 - R = 500 Ohm\n');
fprintf('3 - R = 1000 Ohm\n');
fprintf('4 - R = 2000 Ohm\n');
fprintf('5 - R = 3000 Ohm\n');
fprintf('6 - R = 4000 Ohm\n');
fprintf('7 - R = 5000 Ohm\n');
fprintf('8 - R = 10000 Ohm\n');

% Prompt the user to choose a resistance value
n = input('Enter your choice (1–10): ');
switch n
    case 1
        load('H10.mat');  H = H10;
        load('X10.mat');  X = X10;
    case 2
        load('H500.mat'); H = H500;
        load('X500.mat'); X = X500;
    case 3
        load('H1k.mat');  H = H1k;
        load('X1k.mat');  X = X1k;
    case 4
        load('H2k.mat');  H = H2k;
        load('X2k.mat');  X = X2k;
    case 5
        load('H3k.mat');  H = H3k;
        load('X3k.mat');  X = X3k;
    case 6
        load('H4k.mat');  H = H4k;
        load('X4k.mat');  X = X4k;
    case 7
        load('H5k.mat');  H = H5k;
        load('X5k.mat');  X = X5k;
    case 8
        load('H10k.mat'); H = H10k;
        load('X10k.mat'); X = X10k;
end

F_input = max(X(:,2));
disp(['maximum force input: ', num2str(F_input), 'N' ])

freq = H(:,1);      % Frequency vector (Hz)
mag = H(:,2);       % Select FRF column
N = length(freq);

figure;
plot(freq, mag);
set(gca, 'TickLabelInterpreter', 'latex');
title('FRF - check number of peaks', 'Interpreter', 'latex');
xlabel('Frequency (Hz)', 'Interpreter', 'latex');
ylabel('Magnitude', 'Interpreter', 'latex');

% Limit frequency range for peak detection
freq_limit = freq >= 7 & freq <= 35;
freq_limit2 = freq >=35 & freq <= 38;
limited_freq = freq(freq_limit);
limited_mag = mag(freq_limit);
limited_freq2 = freq(freq_limit2);
limited_mag2 = mag(freq_limit2);

% Find peaks only in this limited range
[peakVals, peakLocs] = findpeaks(limited_mag, limited_freq, ...
    'MinPeakProminence', max(limited_mag)*0.04 , 'MinPeakDistance', 0.5);
[peakVals2, peakLocs2] = findpeaks(limited_mag2, limited_freq2, ...
    'MinPeakProminence', max(limited_mag2)*0.001);

[peakLocs, sortIdx] = sort(peakLocs);
peakVals = peakVals(sortIdx);
[peakLocs2, sortIdx2] = sort(peakLocs2);
peakVals2 = peakVals2(sortIdx2);

% matricies to store values
zeta_vals = zeros(length(peakLocs),1);
wn_vals = zeros(length(peakLocs),1);
zeta_vals2 = zeros(length(peakLocs2),1);
wn_vals2 = zeros(length(peakLocs2),1);

all_peakLocs = [peakLocs; peakLocs2];
[all_peakLocs, sortIdx] = sort(all_peakLocs);
all_peakvals = [peakVals; peakVals2];
[all_peakvals, sortIdx2] = sort(all_peakvals);

% Combine peaks and sort
all_peakLocs = [peakLocs; peakLocs2];
all_peakVals = [peakVals; peakVals2];

% Sort based on frequency
[all_peakLocs, sortIdx] = sort(all_peakLocs);
all_peakVals = all_peakVals(sortIdx);

% Initialize storage
zeta_i = zeros(length(all_peakLocs), 1);
wn_i = zeros(length(all_peakLocs), 1);

% Loop to calculate damping and natural frequency
for i = 1:length(all_peakLocs)
    peak_freq = all_peakLocs(i);
    peak_mag = all_peakVals(i);

    f_range = (freq > peak_freq - 2) & (freq < peak_freq + 2);
    local_freq = freq(f_range);
    local_FRF = mag(f_range);

    half_power = peak_mag / sqrt(2);

    idx1 = find(local_FRF < half_power & local_freq < peak_freq, 1, 'last');
    idx2 = find(local_FRF < half_power & local_freq > peak_freq, 1, 'first');

    if ~isempty(idx1) && ~isempty(idx2)
        f1 = local_freq(idx1);
        f2 = local_freq(idx2);

        zeta = (f2 - f1) / (2 * peak_freq);
        wn = peak_freq * 2 * pi;

        zeta_i(i) = zeta;
        wn_i(i) = wn;
    else
        zeta_i(i) = NaN;
        wn_i(i) = NaN;
    end
end

% Output table
T = table(all_peakLocs, wn_i, zeta_i, ...
    'VariableNames', {'Peak Frequency Hz','Natural Freq rad_s','Zeta'});

disp(T);

%% Model 
% Declare Parameters
roh_m1 = 2700; a_m1 = 30*10^-3; b_m1 = 50*10^-3; c_m1 = 75*10^-3; 
roh_m2 = 7850; a_m2 = 27*10^-3; b_m2 = 38*10^-3; c_m2 = 38*10^-3; 
roh_m3 = 7850; a_m3 = 50*10^-3; b_m3 = 3*10^-3; c_m3 = 300*10^-3; 

% Volume 
vol_m1 = a_m1 * b_m1 * c_m1; m1 = roh_m1 * vol_m1; 
vol_m2 = a_m2 * b_m2 * c_m2; m2 = roh_m2 * vol_m2; 
vol_m3 = a_m3 * b_m3 * c_m3; m3 = roh_m3 * vol_m3; 

% Material properties
E = 200e9; 
I = (a_m3 * b_m3^3) / 12; 

k_eq = 3 * E * I / (c_m3)^3 * 0.66; 
k = 6300; 

%% strucutal matrices 
% Equivalent mass 
M_eq = m1 + m2 + (33/140) * m3; 
m_eq = m1 + (33/140) * m3; 

n =10;
% Mass matrix
M = zeros(n);
for i = 1:n
    if mod(i, 2) == 0 
        M(i, i) = M_eq;
    else 
        M(i, i) = m_eq;
    end
end

% Stiffness matrix
K = zeros(n);
for i = 1:n-1
    K(i, i) = 2 * k;
    K(i, i+1) = -k;
    K(i+1, i) = -k;
end
for i = 1:n
    K(i, i) = K(i, i) + k_eq;
end
K(1, 1) = k_eq + k;
K(n, n) = k_eq + k;

% natural frequencies
[phi, omega2] = eig(K, M); 
omega_1 = sqrt(diag(omega2)); 
f_natural = omega_1 / (2 * pi); 


%% finding damping 
% Damping ratios (column vector)
c_i= diag(2*wn_i.*zeta_i);
C = inv(phi')*c_i*inv(phi);

RL_range = logspace(log10(0.5*10^3),log10(5*10^6),50);

max_P = zeros(size(RL_range));
max_V = zeros(size(RL_range)); 

for q = 1:length(RL_range)

    R_L = RL_range(q);

    %% Setting up matrices
n=size(M,1); % number of cells
% calcuating e31 and coefficients 
hp = 3*10^-4; hs= 3*10^-3; hpc = (hp+hs)/2;
b=0.014; % active width
d31 = -170*1e-12;
E = 15.857 *10^9; 
e31= d31*E; 
corfactor1=0.25*10^-2;
corfactor2=2*10^-2;

xp = 2*e31*b*hpc*corfactor1; % the coupling coefficient for one 
kr = e31* b*hpc*corfactor2; % the coupling coefficient for the other
C_p = 127*1e-9 ; % farads 

% R_L = 10*10^3;        % Load resistance in ohms 


Rinvmat=(1/R_L)*eye(n);
THETAmat1=xp.*eye(n);
THETAmat2= kr.*eye(n);
CPmat=C_p*eye(n);
    %% Setting up state space 
    
    A=[zeros(n) eye(n) zeros(n)
        -M\K    -M\C    M\THETAmat1
        zeros(10) -CPmat\THETAmat2 -CPmat\Rinvmat];
    
    %% pizeo only on DOF1
    A(22:end,:)=[];
    A(:,22:end)=[];
    
    s=sort(eig(A));
    
    %% finding natural frequencies
    omega_n=sqrt(real(s).^2+imag(s).^2);
    freq=omega_n/2/pi;
    dampingratio=-real(s)./omega_n;
    
    
    %% Forming FRF 
    
    I = ones(size(A));
    omega = transpose((2:0.001:40)*2*pi);
    FRF=zeros(size(A,1),size(A,2),length(omega));
    
    for i = 1:length(omega)
        w = omega(i);
        I = eye(size(A));
        D = 1j * w * I - A;
        FRF(:,:,i)=inv(D);
  
    end
        % Frequency vector for FRF (same as omega used above)
    freq_vector = omega / (2*pi); % Hz

    % Find FRF magnitude at DOF 21 (voltage output)
    FRF_mag = squeeze(abs(FRF(21,1,:)));

    % Limit to frequency range for first mode (e.g., 5–10 Hz)
    freq_range = freq_vector >= 5 & freq_vector <= 10;
    limited_freq = freq_vector(freq_range);
    limited_FRF_mag = FRF_mag(freq_range);

    % Find peak in this range (assumed to be first mode)
    [peakVals, peakFreqs] = findpeaks(limited_FRF_mag, limited_freq);

    if ~isempty(peakVals)
        [~, idx_peak] = max(peakVals);
        V_peak = peakVals(idx_peak);
    else
        V_peak = 0; % fallback in case no peak found
    end

    V_output = V_peak * F_input;
    max_V(q) = V_output;
    max_P(q) = (V_output^2 / R_L) * 1e6; % in μW
    

    

end 

figure;
yyaxis left;
plot(RL_range/1e+3, max_P, '-b', 'LineWidth', 2);
ylabel('Power ($\mu$W)', 'FontSize', 25, 'Interpreter', 'latex');
xlabel('Load resistance (k$\Omega$)', 'FontSize', 25, 'Interpreter', 'latex');

yyaxis right;
plot(RL_range/1e+3, max_V, '-r', 'LineWidth', 2);
ylabel('Load voltage (V)', 'FontSize', 25, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
legend({'Power', 'Voltage'}, 'FontSize', 25, 'Interpreter', 'latex');
grid on;

% Adjust axis limits and tick marks
xlim([0 1000]); % Set x-axis from 0 to 1000 kΩ
ylim([0 max(max_P)]); % Adjust power range
yyaxis right;
ylim([0 max(max_V)]); % Adjust voltage range

% Find the index of the maximum power
[max_power, idx] = max(max_P);
% Find the corresponding RL value
optimal_RL = RL_range(idx);

disp(['Max Power: ', num2str(max(max_P)), ' μW']);
disp(['Optimal RL: ', num2str(optimal_RL/1e+3), ' KΩ']);