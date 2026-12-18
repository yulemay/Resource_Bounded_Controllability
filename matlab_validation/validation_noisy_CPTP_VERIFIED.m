
function validation_noisy_CPTP_VERIFIED(model, run_all, solver_name)

if nargin < 1
    model = 'g1CN';
end

if nargin < 2
    run_all = true;
end

if nargin < 3
    solver_name = 'evolve_solver';
end

model = char(model);
solver_name = char(solver_name);

% ============================================================
% LOAD VERIFIED CPTP VALIDATION INPUTS
% ============================================================

s = load('revision_1/validation_matlab_input_CPTP_VERIFIED.mat');

manifest = readtable( ...
    'revision_1/validation_57_CPTP_matlab_manifest_VERIFIED.csv', ...
    'TextType', 'string');

assert(height(manifest) == double(s.N_cases));

assert(isequal( ...
    double(manifest.job_id(:)), ...
    double(s.case_job_id(:))));

T = double(s.T);
M = double(s.M);
K = double(s.K);

omega1 = double(s.omega1);
omegaq1 = double(s.omegaq1);
omegad = double(s.omegad);

delta_q1 = omegaq1 - omegad;

g1 = 50;
gamma1 = 0;

switch model

    case 'g1CN'

        regime_code = 1;

        V_S1 = 0;
        gamma0 = 0;

        dBath = 1;

        solver_used = 'analytic_unitary_midpoint';

    case 'g2QNCN'

        regime_code = 2;

        V_S1 = 2*pi*45e6;
        gamma0 = 2*pi*1e3;

        dBath = 4;

        solver_used = solver_name;

        assert(~isempty(which(solver_name)), ...
            ['Solver not found: ', solver_name]);

        evolve = str2func(solver_name);

    otherwise

        error('Choose g1CN or g2QNCN.');

end

assert(M == 1000);
assert(K == 1000);

% ============================================================
% SELECT SIMULATION JOBS
% ============================================================

job_ids = find(s.job_regime(:) == regime_code);

if ~run_all

    % Pilot:
    % Haar 232 at low, transition and saturation budgets.
    %
    % For g2QNCN, additionally include the strongest
    % raw Choi physicality violation: Haar 675, low budget.

    selected = ...
        manifest.regime == string(model) & ...
        manifest.sweep == "amp_sigma_2d" & ...
        manifest.haar_index == 232;

    if strcmp(model, 'g2QNCN')

        selected = selected | ( ...
            manifest.regime == "g2QNCN" & ...
            manifest.sweep == "amp_sigma_2d" & ...
            manifest.haar_index == 675 & ...
            manifest.region == "Low-resource");

    end

    job_ids = intersect( ...
        job_ids, unique(manifest.job_id(selected)));

end

NJ = numel(job_ids);

fprintf('\nRegime: %s\n', model);
fprintf('Simulation jobs: %d\n', NJ);
fprintf('Monte Carlo realisations: %d\n', K);
fprintf('Solver: %s\n\n', solver_used);

% ============================================================
% PAULI MATRICES AND INITIAL STATES
% ============================================================

I = eye(2);

X = [0 1; 1 0];
Y = [0 -1i; 1i 0];
Z = [1 0; 0 -1];

paulis = {X, Y, Z};

rho_init = cell(6,1);

for p = 1:3

    rho_init{2*p-1} = (I + paulis{p}) / 2;
    rho_init{2*p}   = (I - paulis{p}) / 2;

end

tGrid = linspace(0, T, M);

N_steps = M - 1;

dt = T / N_steps;

t_mid = 0.5 * ...
    (tGrid(1:end-1) + tGrid(2:end));

% ============================================================
% ORIGINAL CLASSICAL NOISE PSD
% ============================================================

f = ([0:(M/2-1), -M/2:-1].' ...
    * (M/T) / M);

Sz = (1e9)./abs(f(1:M/2)) ...
    + (1e-9)*abs(f(1:M/2));

Sz(1) = Sz(2);

% ============================================================
% FULL QUBIT-BATH LIOUVILLIAN FOR g2QNCN
% ============================================================

if regime_code == 2

    I_bath = speye(dBath);

    dTot = 2*dBath;

    sig_x1 = kron(X, I_bath);
    sig_y1 = kron(Y, I_bath);
    sig_z1 = kron(Z, I_bath);

    sp = 0.5*(X + 1i*Y);

    sig_p1 = kron(sp, I_bath);
    sig_m1 = sig_p1';

    a = diag(sqrt(1:dBath-1), 1);

    aBath = kron(I, a);

    nBathE = aBath' * aBath;

    H_static = ...
        0.5*delta_q1*sig_z1 ...
        + omegad*nBathE ...
        + V_S1*sig_p1*aBath ...
        + conj(V_S1)*aBath'*sig_m1;

    L_ops = {
        sqrt(gamma0)*aBath;
        sqrt(gamma1)*aBath'
    };

    H_beta1 = g1*sig_z1;

    Id = speye(dTot);

    Bop = sparse(dTot^2, dTot^2);

    for l = 1:numel(L_ops)

        C = L_ops{l};

        CdC = C'*C;

        Bop = Bop ...
            + kron(conj(C), C) ...
            - 0.5*( ...
                kron(Id, CdC) ...
                + kron(CdC.', Id));

    end

    Liouv = @(H) -1i*( ...
        kron(Id,H) - kron(H.',Id));

    L0 = Liouv(H_static) + Bop;

    Lx1 = Liouv(sig_x1);
    Ly1 = Liouv(sig_y1);
    Lb1 = Liouv(H_beta1);

    % Bath initialized in vacuum

    v = zeros(dBath,1);
    v(1) = 1;

    vacBath = v*v';

    Y_init = complex(zeros(dTot^2,6));

    for p = 1:6

        rho_full = kron(rho_init{p}, vacBath);

        Y_init(:,p) = rho_full(:);

    end

    obsSys = {
        sig_x1, sig_y1, sig_z1
    };

end

% ============================================================
% OUTPUT DIRECTORY
% ============================================================

out_dir = fullfile( ...
    'revision_1', 'matlab_noisy_CPTP_VERIFIED');

if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

% ============================================================
% INDEPENDENT SIMULATION OF SELECTED PULSES
% ============================================================

for j = 1:NJ

    job_id = job_ids(j);

    pulse_parameters = double( ...
        s.pulse_phys(:,:,:,job_id));

    assert(isequal(size(pulse_parameters),[2,10,3]));

    assert(all(pulse_parameters(:,:,3) > 0,'all'));

    seed = 20261207 + job_id;

    out_file = fullfile(out_dir, sprintf( ...
        '%s_%s_job_%03d.mat', ...
        model, solver_used, job_id));

    % Reuse completed simulations only after verification.

    if exist(out_file, 'file')

        previous = load(out_file);

        assert(previous.job_id == job_id);
        assert(previous.seed == seed);

        assert(previous.T == T);
        assert(previous.M == M);
        assert(previous.K == K);

        assert(previous.omega1 == omega1);
        assert(previous.omegaq1 == omegaq1);
        assert(previous.omegad == omegad);

        assert(previous.g1 == g1);
        assert(previous.V_S1 == V_S1);
        assert(previous.gamma0 == gamma0);
        assert(previous.gamma1 == gamma1);

        assert(strcmp(previous.model, model));

        assert(strcmp( ...
            previous.solver_used, solver_used));

        assert(isequal( ...
            previous.pulse_parameters, ...
            pulse_parameters));

        assert(isequal( ...
            size(previous.data_MC), [K,6,3]));

        assert(all(isfinite(previous.data_MC),'all'));

        fprintf( ...
            'Job %d/%d | ID %d | Already completed\n', ...
            j, NJ, job_id);

        continue;

    end

    fprintf('\nJob %d/%d | ID %d\n', ...
        j, NJ, job_id);

    tic;

    rng(seed, 'twister');

    % ========================================================
    % EXACT SELECTED GAUSSIAN WAVEFORMS
    %
    % No random pulse generation.
    % No additional amplitude or width scaling.
    % ========================================================

    gaussian = @(idx,t) sum( ...
        pulse_parameters(idx,:,1) .* ...
        exp(-0.5 * ( ...
            (t-pulse_parameters(idx,:,2)) ./ ...
            pulse_parameters(idx,:,3)).^2));

    u_x1 = (omega1/2) * ...
        arrayfun(@(tm) gaussian(1,tm), t_mid);

    u_y1 = -(omega1/2) * ...
        arrayfun(@(tm) gaussian(2,tm), t_mid);

    % ========================================================
    % ORIGINAL MONTE CARLO NOISE GENERATOR
    % ========================================================

    beta = generate_arbitrary_noise(Sz, T, M, K);

    noise_time = reshape(beta,K,M);

    beta1_mid = 0.5 * ( ...
        noise_time(:,1:end-1) ...
        + noise_time(:,2:end));

    data_MC = zeros(K,6,3);

    max_trace_error = 0;
    max_hermiticity_error = 0;

    max_unitarity_error = NaN;
    analytic_check_error = NaN;

    % ========================================================
    % CLASSICAL NOISE: DECOUPLED TWO-LEVEL PROPAGATION
    % ========================================================

    if regime_code == 1

        % Each row represents one Monte Carlo propagator.
        %
        % U = [U11 U12; U21 U22]

        U11 = complex(ones(K,1));
        U12 = complex(zeros(K,1));
        U21 = complex(zeros(K,1));
        U22 = complex(ones(K,1));

        % Propagate all K realisations simultaneously.

        for k = 1:N_steps

            hx = u_x1(k);
            hy = u_y1(k);

            hz = 0.5*delta_q1 ...
                + g1*beta1_mid(:,k);

            h = sqrt(hx^2 + hy^2 + hz.^2);

            c = cos(h*dt);

            sn = zeros(K,1);

            nonzero = h > 0;

            sn(nonzero) = ...
                sin(h(nonzero)*dt)./h(nonzero);

            sn(~nonzero) = dt;

            % Exact exponential of -i H dt

            E11 = c - 1i*hz.*sn;
            E22 = c + 1i*hz.*sn;

            E12 = (-1i*hx-hy).*sn;
            E21 = (-1i*hx+hy).*sn;

            % U_next = E * U

            a11 = E11.*U11 + E12.*U21;
            a12 = E11.*U12 + E12.*U22;

            a21 = E21.*U11 + E22.*U21;
            a22 = E21.*U12 + E22.*U22;

            U11 = a11;
            U12 = a12;
            U21 = a21;
            U22 = a22;

        end

        % ====================================================
        % VERIFY ANALYTIC PROPAGATION AGAINST MATLAB expm
        % ====================================================

        U_ref = eye(2);

        for k = 1:N_steps

            H = u_x1(k)*X ...
                + u_y1(k)*Y ...
                + (0.5*delta_q1 ...
                + g1*beta1_mid(1,k))*Z;

            U_ref = expm(-1i*H*dt)*U_ref;

        end

        U_test = [
            U11(1), U12(1);
            U21(1), U22(1)
        ];

        analytic_check_error = norm( ...
            U_test-U_ref,'fro');

        assert(analytic_check_error < 1e-9);

        max_unitarity_error = 0;

        % Evaluate original 18 expectations.

        for r = 1:K

            U = [
                U11(r), U12(r);
                U21(r), U22(r)
            ];

            max_unitarity_error = max( ...
                max_unitarity_error, ...
                norm(U'*U-I,'fro'));

            for p = 1:6

                rho_final = U*rho_init{p}*U';

                max_trace_error = max( ...
                    max_trace_error, ...
                    abs(trace(rho_final)-1));

                max_hermiticity_error = max( ...
                    max_hermiticity_error, ...
                    norm(rho_final-rho_final','fro'));

                for m = 1:3

                    data_MC(r,p,m) = real( ...
                        trace(paulis{m}*rho_final));

                end

            end

        end

        assert(max_unitarity_error < 1e-9);

    % ========================================================
    % QUANTUM + CLASSICAL NOISE:
    % ORIGINAL QUBIT-BATH LIOUVILLIAN PROPAGATION
    % ========================================================

    else

        for r = 1:K

            Ystate = Y_init;

            for k = 1:N_steps

                cx1 = u_x1(k);
                cy1 = u_y1(k);

                b1 = beta1_mid(r,k);

                Mgen = L0 ...
                    + cx1*Lx1 ...
                    + cy1*Ly1 ...
                    + b1*Lb1;

                E = evolve(full(Mgen)*dt);

                Ystate = E*Ystate;

            end

            for p = 1:6

                rho_final = reshape( ...
                    Ystate(:,p), dTot,dTot);

                max_trace_error = max( ...
                    max_trace_error, ...
                    abs(trace(rho_final)-1));

                max_hermiticity_error = max( ...
                    max_hermiticity_error, ...
                    norm(rho_final-rho_final','fro'));

                for m = 1:3

                    data_MC(r,p,m) = real( ...
                        trace(obsSys{m}*rho_final));

                end

            end

            if mod(r,50) == 0 || r == K

                fprintf( ...
                    '  Monte Carlo %d/%d\n',r,K);

            end

        end

    end

    % ========================================================
    % MONTE CARLO ENSEMBLE AVERAGE
    % ========================================================

    expectations = squeeze(mean(data_MC,1));

    % Preserve original flattened dataset convention:
    % X+, X-, Y+, Y-, Z+, Z-;
    % each measured in X,Y,Z.

    data = reshape(expectations.',1,[]);

    assert(all(isfinite(data_MC),'all'));

    assert(max(abs(data_MC),[],'all') <= 1+1e-7);

    assert(max_trace_error < 1e-7);

    assert(max_hermiticity_error < 1e-7);

    elapsed_seconds = toc;

    % ========================================================
    % SAVE COMPLETED JOB
    % ========================================================

    temp_file = [out_file, '.temp.mat'];

    save(temp_file, ...
        'model', ...
        'job_id', ...
        'seed', ...
        'pulse_parameters', ...
        'data', ...
        'data_MC', ...
        'expectations', ...
        'T', 'M', 'K', 'dt', ...
        'omega1', 'omegaq1', 'omegad', 'delta_q1', ...
        'g1', 'V_S1', 'gamma0', 'gamma1', ...
        'dBath', 'solver_used', ...
        'max_trace_error', ...
        'max_hermiticity_error', ...
        'max_unitarity_error', ...
        'analytic_check_error', ...
        'elapsed_seconds', ...
        '-v7');

    movefile(temp_file,out_file);

    fprintf('Trace residual: %.3e\n', ...
        max_trace_error);

    fprintf('Hermiticity residual: %.3e\n', ...
        max_hermiticity_error);

    fprintf('Elapsed time: %.2f seconds\n', ...
        elapsed_seconds);

    fprintf('Saved: %s\n',out_file);

end

fprintf('\n%s validation jobs completed.\n',model);

end

% ============================================================
% ORIGINAL NOISE GENERATOR
%
% Retained from the original dataset-generation simulator.
% ============================================================

function beta = generate_arbitrary_noise(P_desired,T,M,K)

    Ts = T/M;
    N = M;

    beta = zeros(1,K,M,1);

    for idx_k = 1:K

        P_temp = sqrt(P_desired*N/Ts) .* ...
            exp(2*pi*1i*rand(N/2,1));

        P_temp = [
            P_temp;
            flipud(conj(P_temp))
        ];

        beta(1,idx_k,:,1) = real(ifft(P_temp));

    end

end
