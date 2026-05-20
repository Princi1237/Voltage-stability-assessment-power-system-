clc; clear; close all;

%% 1 — Load case and run power flow
mpc    = ext2int(loadcase('case14'));
i2e    = mpc.order.bus.i2e;
result = runpf(mpc);

Vmag     = result.bus(:,8);
Va       = result.bus(:,9);
Pd       = result.bus(:,3);
Qd       = result.bus(:,4);
bus_type = result.bus(:,2);

G = find(bus_type ~= 1)';
L = find(bus_type == 1)';
N = size(result.bus, 1);

V    = Vmag .* exp(1j * deg2rad(Va));
S    = (Pd + 1j*Qd) / mpc.baseMVA;

[Ybus, ~, ~] = makeYbus(mpc);
Zbus = full(inv(Ybus));
Z_th = diag(Zbus);
Ibus = Ybus * V;

%% 2 — Thevenin equivalent
Vsi = zeros(N,1);
Seq = zeros(N,1);
for i = L
    Vsi(i) = V(i) - Z_th(i)*Ibus(i);
    I_th   = (Vsi(i) - V(i)) / Z_th(i);
    Seq(i) = V(i) * conj(I_th);
end

%% 3 — Stability indices: VDC, LDC, EDC

EDC     = zeros(N,1);
VDC     = zeros(N,1);
LDC     = zeros(N,1);
Sef_arr = zeros(N,1);

for i = L
    Vs  = abs(Vsi(i));
    Zii = abs(Z_th(i));
    Sm  = abs(Seq(i));
    b   = angle(Seq(i)) - angle(Z_th(i));

    Sef  = Sm * (1 + cos(b));
    Sef_arr(i) = Sef;

    Vdm2 = Vs^2 - 2*Zii*Sef;
    Vdp2 = Vs^2 + 2*Zii*Sm*(1 - cos(b));

    VDC(i) = 0.5 * sqrt(max(0, Vdm2*Vdp2));
    LDC(i) = Vdm2 / 2;
    EDC(i) = VDC(i) + LDC(i);
end

data        = [L', VDC(L), LDC(L), EDC(L)];
data_sorted = sortrows(data, 4);
top10_mat   = data_sorted(1:min(10,end), :);
data_disp   = top10_mat;
data_disp(:,1) = i2e(top10_mat(:,1));
T = array2table(data_disp, 'VariableNames', {'Bus','VDC','LDC','EDC'});
disp(T);

%% 4 — Thevenin equivalent
Vsi2 = zeros(N,1);
Seq2 = zeros(N,1);
for i = L
    Vsi2(i) = sum(Zbus(i,G) .* Ibus(G).');
    I_th    = (Vsi2(i) - V(i)) / Z_th(i);
    Seq2(i) = V(i) * conj(I_th);
end

%% 5 — Load participation factors (Eq.29–30)

rho_p = zeros(N,N);
for i = L
    Peqi = real(Seq2(i));         
    for j = L
        rho_p(i,j) = real((conj(Zbus(i,j))/conj(Z_th(i))) * (V(i)/V(j)) * S(j)) / Peqi;
    end
end

rho_q = zeros(N,N);
for i = L
    Qeqi = imag(Seq2(i));         
    for j = L
        rho_q(i,j) = imag((conj(Zbus(i,j))/conj(Z_th(i))) * (V(i)/V(j)) * S(j)) / Qeqi;
    end
end

%% 6 — Generator participation factors
rho_G = zeros(N,N);
for i = L
    denom = sum(abs(Zbus(i,G) .* Ibus(G).'));
    for j = G
        rho_G(i,j) = abs(Zbus(i,j) * Ibus(j)) / denom;
    end
end

%% 7 — Branch participation factors (Eq.34–35)
branch = mpc.branch;
fbus   = branch(:,1);
tbus   = branch(:,2);
y_br   = 1 ./ (branch(:,3) + 1j*branch(:,4));
nbr    = length(fbus);

Y_branch = zeros(N,N);
for k = 1:nbr
    f = fbus(k);  t = tbus(k);
    Y_branch(f,t) = Y_branch(f,t) - y_br(k);
    Y_branch(t,f) = Y_branch(t,f) - y_br(k);
    Y_branch(f,f) = Y_branch(f,f) + y_br(k);
    Y_branch(t,t) = Y_branch(t,t) + y_br(k);
end

rho_B_vec = zeros(N,N);
for i = 1:N
    for j = 1:N
        rho_B_vec(i,j) = -Y_branch(i,j) * (Z_th(i) - Zbus(i,j));
    end
    rho_B_vec(i,i) = -Y_branch(i,i) * Zbus(i,i);
end

rho_B = zeros(N,N);
for i = 1:N
    den        = sum(abs(rho_B_vec(i,:)));
    rho_B(i,:) = abs(rho_B_vec(i,:)) / den;
end

%% 8 — Voltage stability surface (Eq.17 isosurface)

bus_s = top10_mat(1,1);
Zii   = abs(Z_th(bus_s));
th_ii = angle(Z_th(bus_s));
th_s  = angle(Seq(bus_s));
beta_s = th_s - th_ii;
Vs_base = abs(Vsi(bus_s));
         
Sef_r = linspace(0, 0.6, 60);
Vs_r  = linspace(0, 1.5, 60);
Vi_r  = linspace(0, 1.5, 60);

[Sef_g, Vs_g, Vi_g] = meshgrid(Sef_r, Vs_r, Vi_r);

Peq_g = Sef_g .* cos(th_s);
Qeq_g = Sef_g .* sin(th_s);

F = (1/Zii^2) .* Vi_g.^4 ...
  + ((2/Zii).*(Peq_g.*cos(th_ii) + Qeq_g.*sin(th_ii)) - Vs_g.^2./Zii^2) .* Vi_g.^2 ...
  + Peq_g.^2 + Qeq_g.^2;

figure;
p = patch(isosurface(Sef_g, Vs_g, Vi_g, F, 0));
isonormals(Sef_g, Vs_g, Vi_g, F, p);
p.FaceColor = [0.85 0.92 1.0];
p.EdgeColor = [0.3 0.3 0.6];
p.FaceAlpha = 0.85;
p.EdgeAlpha = 0.4;
hold on;

% POC boundary on surface: Vs^2 = 2*Zii*Sef => Vi* = Vs/sqrt(2)
Sef_poc = linspace(0, 0.6, 200);
Vs_poc  = sqrt(2 * Zii * Sef_poc);
Vi_poc  = Vs_poc / sqrt(2);
valid   = Vs_poc <= 1.5;
plot3(Sef_poc(valid), Vs_poc(valid), Vi_poc(valid), ...
      'k--', 'LineWidth', 2, 'DisplayName', 'POC line');

% Projection of POC line on floor (Vi=0)
plot3(Sef_poc(valid), Vs_poc(valid), zeros(1,sum(valid)), ...
      'k:', 'LineWidth', 1.5, 'DisplayName', 'Projection of POC');

% Constant Vsi line on surface (Vs = Vs_base)
Sef_cVs_max = min(Vs_base^2/(2*Zii), 0.6);
Sef_cVs  = linspace(0, Sef_cVs_max, 100);
disc_cVs = (Vs_base^2 - 2*Zii*Sef_cVs*(1+cos(beta_s))) .* ...
           (Vs_base^2 + 2*Zii*Sef_cVs*(1-cos(beta_s)));
Vi2_cVs  = ((Vs_base^2 - 2*Zii*Sef_cVs*cos(beta_s)) + sqrt(max(0, disc_cVs))) / 2;
Vi_cVs   = sqrt(max(0, Vi2_cVs));
plot3(Sef_cVs, repmat(Vs_base,1,100), Vi_cVs, ...
      'b-', 'LineWidth', 2, 'DisplayName', sprintf('Constant V_{si}=%.2f', Vs_base));

% Power flow path (5 points along constant Vsi line)
n_pts    = 5;
Sef_pts  = linspace(abs(Seq(bus_s))*(1+cos(beta_s)), Sef_cVs_max*0.97, n_pts);
disc_pts = (Vs_base^2 - 2*Zii*Sef_pts*(1+cos(beta_s))) .* ...
           (Vs_base^2 + 2*Zii*Sef_pts*(1-cos(beta_s)));
Vi2_pts  = ((Vs_base^2 - 2*Zii*Sef_pts*cos(beta_s)) + sqrt(max(0,disc_pts))) / 2;
Vi_pts   = sqrt(max(0, Vi2_pts));

% Floor projections and vertical drop lines
plot3(Sef_pts, repmat(Vs_base,1,n_pts), zeros(1,n_pts), ...
      'ko', 'MarkerFaceColor','k', 'MarkerSize', 5);
for k = 1:n_pts
    plot3([Sef_pts(k) Sef_pts(k)], [Vs_base Vs_base], [0 Vi_pts(k)], ...
          'k:', 'LineWidth', 0.8);
    text(Sef_pts(k)+0.01, Vs_base+0.02, Vi_pts(k)+0.03, num2str(k), 'FontSize', 9);
    text(Sef_pts(k)+0.01, Vs_base+0.02, 0.01, sprintf('%d''',k), 'FontSize', 8, 'Color',[0.4 0.4 0.4]);
end

% Power flow path on surface
plot3(Sef_pts, repmat(Vs_base,1,n_pts), Vi_pts, ...
      'r--o', 'LineWidth', 1.8, 'MarkerFaceColor','r', 'MarkerSize', 6, ...
      'DisplayName', 'Power flow path');

% POC tip (only plot if within Sef range)
Sef_tip = Vs_base^2/(2*Zii);
Vi_tip  = Vs_base/sqrt(2);
if Sef_tip <= 0.6
    plot3(Sef_tip, Vs_base, Vi_tip, 'k^', 'MarkerFaceColor','k', ...
          'MarkerSize', 9, 'DisplayName', 'POC');
    text(Sef_tip-0.1, Vs_base, Vi_tip+0.05, ...
         '(S_{ef,max}, V_i^*, V_{si})', 'FontSize', 8);
end

% ---- Axis labels ----
xlabel('S_{ef(i)} [pu]', 'FontSize', 12);
ylabel('V_s [pu]',       'FontSize', 12);
zlabel('V_i [pu]',       'FontSize', 12);
title('F(S_{ef(i)}, V_{si}, V_i) = 0', 'FontSize', 13);

% ---- Axis limits with shortened Sef ----
axis([0 0.6  0 1.5  0 1.5]);

view(50, 20);
lighting gouraud;
camlight('headlight');
legend('Location','northwest', 'FontSize', 8);
grid on;
hold off;


%% 9 — Nose curve (P-V curve) for the weakest bus
bus_n = top10_mat(1,1);
Zii   = full(abs(Z_th(bus_n)));
th_ii = angle(Z_th(bus_n));
Vs    = full(abs(Vsi(bus_n)));
th_s  = angle(Seq(bus_n));
b     = th_s - th_ii;

Sef_poc = Vs^2 / (2*Zii*(1 + cos(b)));
fprintf('\nBus %d collapse at Sef = %.4f pu\n', i2e(bus_n), Sef_poc);

Sef_v = linspace(0, 5*Sef_poc, 800);
Vi_up = NaN(size(Sef_v));
Vi_lo = NaN(size(Sef_v));

for k = 1:length(Sef_v)
    Sm  = Sef_v(k);
    Peq = Sm*cos(th_s);  Qeq = Sm*sin(th_s);
    A   = 1/Zii^2;
    B   = (2/Zii)*(Peq*cos(th_ii) + Qeq*sin(th_ii)) - Vs^2/Zii^2;
    C   = Peq^2 + Qeq^2;
    D   = B^2 - 4*A*C;
    if D >= 0
        if (-B + sqrt(D))/(2*A) > 0, Vi_up(k) = sqrt((-B+sqrt(D))/(2*A)); end
        if (-B - sqrt(D))/(2*A) > 0, Vi_lo(k) = sqrt((-B-sqrt(D))/(2*A)); end
    end
end

figure;
plot(Sef_v, Vi_up, 'b',   'LineWidth', 2); hold on;
plot(Sef_v, Vi_lo, 'r--', 'LineWidth', 2);
plot(Sef_poc, Vs/sqrt(2), 'ko', 'MarkerSize', 8, 'LineWidth', 2);
xlabel('|S_{eq}| (pu)'); ylabel('V_i (pu)');
title(['Nose Curve — Bus ', num2str(i2e(bus_n))]);
legend('Stable branch','Unstable branch','Collapse (POC)');
grid on;
xlim([0 1.5*Sef_poc]); ylim([0 1.5]);


%% 10 — Stress analysis: before/after comparison
opt    = mpoption('verbose', 0, 'out.all', 0);
n_pick = min(9, size(data_sorted,1));

% Build the list of internal bus IDs to stress (column 1 of data_sorted)
stress_bus_ids = data_sorted(1:n_pick, 1);

r1 = min(3, n_pick);
r2 = min(7, n_pick);
if r1 == r2, r1 = max(1, r2-1); end
chosen = stress_bus_ids([r1, r2]);

SEP = repmat('-', 1, 62);

for ci = 1:2
    bus_c  = chosen(ci);
    rank_c = [r1, r2];  rank_c = rank_c(ci);

    Vsi_c0  = V(bus_c) - Z_th(bus_c)*Ibus(bus_c);
    Seq_c0  = V(bus_c) * conj((Vsi_c0 - V(bus_c)) / Z_th(bus_c));
    b_c0    = angle(Seq_c0) - angle(Z_th(bus_c));
    Sef_c0  = abs(Seq_c0) * (1 + cos(b_c0));

    lam_h  = 1.0;
    Vs_h   = abs(Vsi_c0);
    Sef_h  = Sef_c0;

    % Thevenin estimate of POC lambda (general b, not b=0 approximation)
    Sm_b    = abs(Seq(bus_c));
    b_b     = angle(Seq(bus_c)) - angle(Z_th(bus_c));
    Sm_poc  = abs(Vsi(bus_c))^2 / (2*abs(Z_th(bus_c))*(1+cos(b_b)));
    lam_est = Sm_poc / Sm_b;

    Zii_c = abs(Z_th(bus_c));

    % First small step to establish path gradient
    mpc_t = mpc;
    mpc_t.bus(bus_c,3) = mpc.bus(bus_c,3) * 1.05;
    mpc_t.bus(bus_c,4) = mpc.bus(bus_c,4) * 1.05;
    res_1 = runpf(mpc_t, opt);
    V1    = res_1.bus(:,8) .* exp(1j*deg2rad(res_1.bus(:,9)));
    Ib1   = Ybus * V1;
    Vsi1  = V1(bus_c) - Z_th(bus_c)*Ib1(bus_c);
    Seq1  = V1(bus_c) * conj((Vsi1 - V1(bus_c)) / Z_th(bus_c));
    b1    = angle(Seq1) - angle(Z_th(bus_c));

    lam_h(end+1)  = 1.05;
    Vs_h(end+1)   = abs(Vsi1);
    Sef_h(end+1)  = abs(Seq1) * (1 + cos(b1));

    % Adaptive stepping loop
    lambda_poc = NaN;
    for iter = 1:80
        kh      = numel(Vs_h);
        Vs_k    = Vs_h(kh);     Sef_k   = Sef_h(kh);    lk = lam_h(kh);
        Vs_km1  = Vs_h(kh-1);   Sef_km1 = Sef_h(kh-1);

        dSef = Sef_k - Sef_km1;
        if abs(dSef) < 1e-12, break; end
        m = (Vs_k - Vs_km1) / dSef;

        % POC check: LDC → 0 at collapse
        if Vs_k^2 - 2*Zii_c*Sef_k <= 1e-6
            lambda_poc = lk;  break;
        end

        if m >= 0
            Sef_next = Vs_k^2 / (2*Zii_c);
        else
            c  = Vs_k - m*Sef_k;
            Aq = m^2;  Bq = 2*m*c - 2*Zii_c;  Cq = c^2;
            dq = Bq^2 - 4*Aq*Cq;
            if dq >= 0
                rts   = [(-Bq+sqrt(dq)), (-Bq-sqrt(dq))] / (2*Aq);
                valid = rts(rts > Sef_k);
                if ~isempty(valid)
                    Sef_int = min(valid);
                else
                    Sef_int = Sef_k * 1.5;
                end
            else
                Sef_int = Sef_k * 1.5;
            end
            Sef_next = (Sef_k + Sef_int) / 2;
        end

        lk_next = lk * (Sef_next / Sef_k);
        lk_next = max(lk_next, lk + 0.01);

        mpc_t = mpc;
        mpc_t.bus(bus_c,3) = mpc.bus(bus_c,3) * lk_next;
        mpc_t.bus(bus_c,4) = mpc.bus(bus_c,4) * lk_next;
        res_n = runpf(mpc_t, opt);

        if ~res_n.success
            lambda_poc = lk;  break;
        end

        Vn   = res_n.bus(:,8) .* exp(1j*deg2rad(res_n.bus(:,9)));
        Ibn  = Ybus * Vn;
        Vsin = Vn(bus_c) - Z_th(bus_c)*Ibn(bus_c);
        Seqn = Vn(bus_c) * conj((Vsin - Vn(bus_c)) / Z_th(bus_c));
        bn   = angle(Seqn) - angle(Z_th(bus_c));

        lam_h(end+1)  = lk_next;
        Vs_h(end+1)   = abs(Vsin);
        Sef_h(end+1)  = abs(Seqn) * (1 + cos(bn));
    end

    if isnan(lambda_poc), lambda_poc = lam_h(end); end
    lambda_s = lambda_poc * 0.995;

    % Stressed power flow
    mpc_s = mpc;
    mpc_s.bus(bus_c, 3) = mpc.bus(bus_c, 3) * lambda_s;
    mpc_s.bus(bus_c, 4) = mpc.bus(bus_c, 4) * lambda_s;
    res_s  = runpf(mpc_s, opt);
    V_s    = res_s.bus(:,8) .* exp(1j*deg2rad(res_s.bus(:,9)));
    S_s    = (res_s.bus(:,3) + 1j*res_s.bus(:,4)) / mpc.baseMVA;
    Ibus_s = Ybus * V_s;

    Vsi_s = zeros(N,1,'like',1j);
    Seq_s = zeros(N,1,'like',1j);
    for i = L
        Vsi_s(i)  = V_s(i) - Z_th(i)*Ibus_s(i);
        I_th_s    = (Vsi_s(i) - V_s(i)) / Z_th(i);
        Seq_s(i)  = V_s(i) * conj(I_th_s);
    end

    % EDC for ALL load buses at stressed operating point
    EDC_s_all = zeros(N,1);
    VDC_s_all = zeros(N,1);
    LDC_s_all = zeros(N,1);
    for i = L
        Vs_i  = abs(Vsi_s(i));   Zii_i = abs(Z_th(i));
        Sm_i  = abs(Seq_s(i));   b_i   = angle(Seq_s(i)) - angle(Z_th(i));
        Sef_i = Sm_i*(1+cos(b_i));
        Vdm2_i = Vs_i^2 - 2*Zii_i*Sef_i;
        Vdp2_i = Vs_i^2 + 2*Zii_i*Sm_i*(1-cos(b_i));
        VDC_s_all(i) = 0.5*sqrt(max(0, Vdm2_i*Vdp2_i));
        LDC_s_all(i) = Vdm2_i/2;
        EDC_s_all(i) = VDC_s_all(i) + LDC_s_all(i);
    end
    VDC_s = VDC_s_all(bus_c);
    LDC_s = LDC_s_all(bus_c);
    EDC_s = EDC_s_all(bus_c);

    Vsi2_s = zeros(N,1);
    Seq2_s = zeros(N,1);
    for i = L
        Vsi2_s(i) = sum(Zbus(i,G) .* Ibus_s(G).');
        Ith2       = (Vsi2_s(i) - V_s(i)) / Z_th(i);
        Seq2_s(i)  = V_s(i) * conj(Ith2);
    end

    rho_p_s = zeros(N,N);
    rho_q_s = zeros(N,N);
    for i = L
        Peqi = real(Seq2_s(i));    
        Qeqi = imag(Seq2_s(i));    
        for j = L
            val          = (conj(Zbus(i,j))/conj(Z_th(i))) * (V_s(i)/V_s(j)) * S_s(j);
            rho_p_s(i,j) = real(val) / Peqi;
            rho_q_s(i,j) = imag(val) / Qeqi;
        end
    end

    rho_G_s = zeros(N,N);
    for i = L
        den = sum(abs(Zbus(i,G) .* Ibus_s(G).'));
        for j = G
            rho_G_s(i,j) = abs(Zbus(i,j)*Ibus_s(j)) / den;
        end
    end

    % Print summary
    P_base_MW     = mpc.bus(bus_c, 3);
    P_stressed_MW = mpc_s.bus(bus_c, 3);
    fprintf('\n%s\n', repmat('=', 1, 70));
    fprintf('  Bus %d (internal %d)  |  Rank %d\n', i2e(bus_c), bus_c, rank_c);
    fprintf('  lambda (ENA analytical estimate)  = %.4f x base\n', lam_est);
    fprintf('  lambda (adaptive scheme, POC)     = %.4f x base\n', lambda_poc);
    fprintf('  lambda (stressed, 0.5%% back-off)  = %.4f x base\n', lambda_s);
    fprintf('  Load at Bus %d: %.2f MW (base)  ->  %.2f MW (stressed)\n', ...
        i2e(bus_c), P_base_MW, P_stressed_MW);
    fprintf('%s\n', repmat('=', 1, 70));

    fprintf('\n  Stability Indices:\n');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %10s  %10s  %10s\n', '', 'EDC', 'VDC', 'LDC');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %10.6f  %10.6f  %10.6f\n', 'Before', EDC(bus_c), VDC(bus_c), LDC(bus_c));
    fprintf('  %-8s  %10.6f  %10.6f  %10.6f\n', 'After',  EDC_s,      VDC_s,      LDC_s);
    fprintf('  %s\n', SEP);

    combined_rho_p = max(abs(rho_p(bus_c, L)), abs(rho_p_s(bus_c, L)));
    [~, ord] = sort(combined_rho_p, 'descend');
    Ltop = L(ord(1:min(5, numel(L))));

    fprintf('\n  Load P-Participation Factor (rho_P) — top 5:\n');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %10s  %10s\n', 'LoadBus', 'Before', 'After');
    fprintf('  %s\n', SEP);
    for k = 1:numel(Ltop)
        j = Ltop(k);
        fprintf('  %-8d  %10.5f  %10.5f\n', i2e(j), rho_p(bus_c,j), rho_p_s(bus_c,j));
    end

    fprintf('\n  Load Q-Participation Factor (rho_Q) — top 5:\n');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %10s  %10s\n', 'LoadBus', 'Before', 'After');
    fprintf('  %s\n', SEP);
    for k = 1:numel(Ltop)
        j = Ltop(k);
        fprintf('  %-8d  %10.5f  %10.5f\n', i2e(j), rho_q(bus_c,j), rho_q_s(bus_c,j));
    end

    % Top-5 generators by base-case rho_G
    [~, gord] = sort(abs(rho_G(bus_c, G)), 'descend');
    Gtop = G(gord(1:min(5, numel(G))));

    fprintf('\n  Generator Participation Factor (rho_G) — top 5:\n');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %10s  %10s\n', 'GenBus', 'Before', 'After');
    fprintf('  %s\n', SEP);
    for k = 1:numel(Gtop)
        j = Gtop(k);
        fprintf('  %-8d  %10.5f  %10.5f\n', i2e(j), rho_G(bus_c,j), rho_G_s(bus_c,j));
    end

    define_constants;  % make sure F_BUS, T_BUS are defined
    % Top-5 branch factors
    [~, bord] = sort(abs(rho_B(bus_c, :)), 'descend');
    Btop = bord(1:min(5, size(mpc.branch,1)));
    
    fprintf('\n  Branch Participation Factor (rho_B) — top 5:\n');
    fprintf('  %s\n', SEP);
    fprintf('  %-8s  %-8s  %10s\n', 'From', 'To', 'Value');
    fprintf('  %s\n', SEP);
    
    for k = 1:numel(Btop)
        br = Btop(k);
        f = i2e(mpc.branch(br, F_BUS));   % from bus
        t = i2e(mpc.branch(br, T_BUS));   % to bus
        
        fprintf('  %-8d  %-8d  %10.5f\n', f, t, rho_B(bus_c, br));
    end

    % EDC ranking of ALL load buses at stressed operating point
    fprintf('\n  EDC Ranking — ALL Load Buses  (after stressing Bus %d to lambda=%.4f):\n', ...
        i2e(bus_c), lambda_s);
    fprintf('  %s\n', SEP);
    fprintf('  %-6s %-8s %-10s %-10s %-10s\n', ...
    'Rank', 'Bus', 'VDC', 'LDC', 'EDC');
        fprintf('  %s\n', SEP);
        all_data_s   = [L', VDC_s_all(L), LDC_s_all(L), EDC_s_all(L)];
        all_sorted_s = sortrows(all_data_s, 4);
    for k = 1:size(all_sorted_s,1)
            marker = '';
    if all_sorted_s(k,1) == bus_c, marker = '  <- stressed'; end
            fprintf('  %-6d %-8d %-10.5f %-10.5f %-10.5f%s\n', k, ...
                i2e(all_sorted_s(k,1)), all_sorted_s(k,2), ...
                all_sorted_s(k,3), all_sorted_s(k,4), marker);
    end    
    fprintf('\n');
end
