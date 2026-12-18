
clear;
clc;

% ============================================================
% RBCF: INDEPENDENT CLOSED-SYSTEM VALIDATION
%
% Use the actual CPTP-selected physical pulses.
% No new pulses or target gates are generated.
% ============================================================

s = load('revision_1/validation_matlab_input_CPTP.mat');

I = eye(2);
X = [0 1; 1 0];
Y = [0 -1i; 1i 0];
Z = [1 0; 0 -1];

paulis = {X, Y, Z};

T = double(s.T);
M = double(s.M);

omega1 = double(s.omega1);
delta = double(s.delta_q1);

tGrid = linspace(0, T, M);

dt = T / (M-1);

t_mid = 0.5 * (tGrid(1:end-1) + tGrid(2:end));

% ============================================================
% CLOSED-SYSTEM SIMULATION JOBS
% ============================================================

job_ids = find(s.job_regime == 0);

NJ = length(job_ids);

U_direct = complex(zeros(2, 2, NJ));

J_direct = complex(zeros(4, 4, NJ));

expectations = zeros(6, 3, NJ);

unitarity_error = zeros(NJ, 1);

pulse_phys = s.pulse_phys(:, :, :, job_ids);

% ============================================================
% SIX PAULI EIGENPROJECTORS
%
% Order:
% X+, X-, Y+, Y-, Z+, Z-
% ============================================================

rho_init = cell(6, 1);

for i = 1:3

    rho_init{2*i-1} = (I + paulis{i}) / 2;
    rho_init{2*i}   = (I - paulis{i}) / 2;

end

% ============================================================
% INDEPENDENT DIRECT PROPAGATION
% ============================================================

for j = 1:NJ

    P = double(pulse_phys(:, :, :, j));

    U = eye(2);

    for k = 1:length(t_mid)

        t = t_mid(k);

        fx = sum( ...
            P(1,:,1) .* ...
            exp(-0.5 * ...
            ((t-P(1,:,2))./P(1,:,3)).^2) ...
        );

        fy = sum( ...
            P(2,:,1) .* ...
            exp(-0.5 * ...
            ((t-P(2,:,2))./P(2,:,3)).^2) ...
        );

        H = 0.5*delta*Z ...
            + 0.5*omega1*fx*X ...
            - 0.5*omega1*fy*Y;

        U = expm(-1i*H*dt) * U;

    end

    U_direct(:,:,j) = U;

    % Exact normalized unitary Choi matrix

    psi_U = U(:) / sqrt(2);

    J_direct(:,:,j) = psi_U * psi_U';

    unitarity_error(j) = norm(U'*U-I, 'fro');

    % Independently simulated expectation values

    for i = 1:6

        rho_final = U * rho_init{i} * U';

        for k = 1:3

            expectations(i,k,j) = real( ...
                trace(paulis{k} * rho_final) ...
            );

        end

    end

    fprintf( ...
        'Job %d/%d | ID %d | Unitarity residual %.3e\n', ...
        j, NJ, job_ids(j), unitarity_error(j) ...
    );

end

% ============================================================
% EVALUATE EVERY MATCHED PULSE-TARGET CASE
% ============================================================

case_rows = find(ismember(s.case_job_id, job_ids));

NC = length(case_rows);

F_MATLAB = zeros(NC, 1);
F_Choi = zeros(NC, 1);

J_min_MATLAB = zeros(NC, 1);

case_ids = s.case_id(case_rows);

for i = 1:NC

    row = case_rows(i);

    job = find(job_ids == s.case_job_id(row));

    U = U_direct(:,:,job);

    G = s.target_gates(:,:,row);

    J = J_direct(:,:,job);

    % Independent direct unitary root fidelity

    F_MATLAB(i) = abs(trace(G'*U)) / 2;

    % Equivalent Choi root fidelity

    psi_G = G(:) / sqrt(2);

    overlap = real(psi_G' * J * psi_G);

    assert(overlap >= -1e-10);
    assert(overlap <= 1+1e-10);

    F_Choi(i) = sqrt(max(0, min(1, overlap)));

    % Stable near-unity infidelity

    z = trace(G'*U);

    if abs(z) > 0

        phase = z / abs(z);

        J_min_MATLAB(i) = ...
            norm(U-phase*G, 'fro')^2 / 4;

    else

        J_min_MATLAB(i) = 1;

    end

end

% ============================================================
% NUMERICAL VERIFICATION
% ============================================================

assert(max(unitarity_error) < 1e-10);

assert(max(abs(F_MATLAB-F_Choi)) < 1e-10);

F_GB_CPTP = s.F_CPTP(case_rows);

error_CPTP = F_GB_CPTP - F_MATLAB;

fprintf('\n========== CLOSED-SYSTEM RESULTS ==========\n');

fprintf('Validation cases: %d\n', NC);
fprintf('Unique simulations: %d\n', NJ);

fprintf('Maximum unitarity residual: %.6e\n', ...
    max(unitarity_error));

fprintf('Maximum Choi fidelity discrepancy: %.6e\n', ...
    max(abs(F_MATLAB-F_Choi)));

fprintf('Mean absolute fidelity error: %.6e\n', ...
    mean(abs(error_CPTP)));

fprintf('Mean signed fidelity error: %+.6e\n', ...
    mean(error_CPTP));

fprintf('Maximum absolute fidelity error: %.6e\n', ...
    max(abs(error_CPTP)));

% ============================================================
% SAVE MATLAB OUTPUT FOR PYTHON
% ============================================================

out_file = 'revision_1/validation_matlab_g0_CPTP.mat';

save(out_file, ...
    'job_ids', ...
    'case_rows', ...
    'case_ids', ...
    'pulse_phys', ...
    'U_direct', ...
    'J_direct', ...
    'expectations', ...
    'F_MATLAB', ...
    'F_Choi', ...
    'J_min_MATLAB', ...
    'unitarity_error', ...
    'T', 'M', 'dt', ...
    'omega1', 'delta', ...
    '-v7');

fprintf('\nSaved: %s\n', out_file);
