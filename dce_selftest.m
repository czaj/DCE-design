function report = dce_selftest(varargin)
%DCE_SELFTEST Check that the DCE-design toolbox computes what it should.
%
%   DCE_SELFTEST runs the test suite and prints one PASS/FAIL line per check;
%   it raises an error if any check fails. report = DCE_SELFTEST returns the
%   checks as a table. DCE_SELFTEST('quick') skips the slower checks.
%
%   What is checked:
%     1. Published designs with published D-errors (Bliemer, Rose & Chorus
%        2017; Hole's dcreate examples; Zwerina, Huber & Kuhfeld), including
%        the shares of tasks with a dominated alternative.
%     2. Information matrices of the multinomial logit, the cross-sectional
%        and the panel mixed logit against numerical second derivatives of
%        the expected log-likelihood; the simulated panel information against
%        the exact one; the panel information by importance sampling against
%        plain simulation with very many draws, also for a long panel.
%     3. The predicted standard errors against a Monte Carlo study that
%        simulates choices and re-estimates the model.
%     4. The search: global optimum of a small problem found by enumeration,
%        constraints, level frequencies, duplicates, reproducibility, the
%        running objective against a fresh evaluation.
%     5. The Ngene translator, blocking, export and the error messages.
%     6. Constraints, dominance and levels of ranges on every task of small
%        problems, parameters that are known, panel designs with few rows,
%        starts that cannot be built, and the remarks of dce_advise.
%     7. Checks of the specification (the reading of every coefficient, units,
%        signs, coefficients that no design can tell apart), the check mode of
%        dce_cli, the sample size, the simulation of the survey with a
%        multinomial logit, the adaptive schedule, values of the wrong type
%        in a specification, a status quo in the dominance list.
%     8. The C-error against the delta method with numerical derivatives, the
%        S-error against the S-estimates, their gradients and bounds, searches
%        on both and on their weighted sum with the D-error, Bayesian priors
%        (the median over the draws), relative weights of the ratios, and
%        Ngene scripts that ask for these criteria.
%     9. The noise figure of a simulated panel criterion: repetitions of the
%        evaluation that equal dce_evaluate with their seeds, the interval,
%        the figure against the spread over other seeds, and the advice.
%    10. The mixed logit estimated in dce_simulate: the simulated
%        log-likelihood against a direct computation, its gradient against
%        numerical derivatives, estimates and standard errors on simulated
%        surveys, both starting values, and few respondents.
%    11. Correlated priors (priorCovariance) and the update of a design after
%        a pilot (dce_update, dce_cli with Update): the prior draws, names
%        and units of the estimates, the comparison of the old and the new
%        design, results of the package DCE, and the errors.
%    12. The quick paths of the search against the general functions, bit
%        for bit, the local search with and without them, exact row keys,
%        and four fixed searches whose designs are pinned.
%    13. Defects that the port of the toolbox to Python found (one check for
%        each correction): the Ngene translator and the reader of .ngd files,
%        identification, panel models without random coefficients, priors
%        that make choices certain, full factorial and orthogonal designs,
%        blocking, advice, report, export, the command line.
%    14. Findings of an independent review of version 0.6.0 before its
%        release (one check for each that changed the code): the update
%        after a pilot (blocks of the old cards, names of the estimates,
%        results of the package DCE, covariance matrices, partial updates,
%        models with one name), constants of several models, probabilities
%        that underflow, the covariance of the mixed logit estimates, the
%        settings a simulation takes from a result, three interchangeable
%        alternatives, evaluations that are not finite, options, dominance
%        rules for attributes with very many levels.
%    15. The mixed logit check of a design for multinomial logits: the spreads
%        of the companion model, its evaluation against dce_evaluate, that it
%        needs no random numbers and changes nothing else, the guard, the
%        options, and where the numbers are reported.

quick = any(strcmpi(varargin, 'quick'));
T = struct('group', {}, 'check', {}, 'pass', {}, 'detail', {});
t0 = tic;

% =========================== 1. published benchmarks =========================
% Bliemer, Rose & Chorus (2017), Tables 3-4: time and cost linear,
% beta = (-0.2, -1.2), 8 tasks, two alternatives; pairs are (time, cost).
sp = struct();
sp.alternatives = {'a', 'b'};
sp.rows = 8;
sp.attributes.time = [10 15 20 25];
sp.attributes.cost = [1 2 3 4];
sp.model.utility.a = 'b_t*time + b_c*cost';
sp.model.utility.b = 'b_t*time + b_c*cost';
sp.model.priors.b_t = -0.2;
sp.model.priors.b_c = -1.2;
brc = { ...
    'O1', [15 3 15 2; 25 1 25 4; 20 4 20 1; 10 2 15 3; 10 3 10 2; 20 1 25 1; 15 2 20 4; 25 4 10 3], 0.304, 8
    'O2', [20 2 10 4; 10 4 25 1; 25 1 15 3; 10 1 20 2; 20 3 15 2; 15 2 10 1; 25 4 20 3; 15 3 25 4], 0.076, 5
    'E1', [10 4 25 1; 25 1 10 4; 10 3 25 2; 25 2 10 3; 20 1 15 4; 15 4 20 1; 20 3 15 2; 15 2 20 3], 0.057, 2
    'E2', [10 4 20 1; 25 2 10 4; 15 4 20 2; 20 1 15 3; 15 3 25 2; 25 2 10 3; 10 3 25 1; 20 1 15 4], 0.064, 0};
for i = 1:size(brc, 1)
    r = dce_evaluate(sp, brc{i, 2}, 'Verbose', 0);
    T = add(T, 'benchmark', sprintf('Bliemer-Rose-Chorus %s: D-error %.3f', brc{i, 1}, brc{i, 3}), ...
        abs(r.models.Derror - brc{i, 3}) < 6e-4, sprintf('%.5f', r.models.Derror));
    T = add(T, 'benchmark', sprintf('Bliemer-Rose-Chorus %s: %d of 8 tasks with a dominated alternative', brc{i, 1}, brc{i, 4}), ...
        size(r.checks.violations, 1) == brc{i, 4}, sprintf('%d', size(r.checks.violations, 1)));
end

% Hole, dcreate slides: wait {0,1,2,5}, flex {0,1}, thoro {0,1}; 8 sets of 2;
% published D-efficiency = 1 / D-error. Rows are (wait, flex, thoro) twice.
sp = struct();
sp.alternatives = {'a', 'b'};
sp.rows = 8;
sp.attributes.wait = [0 1 2 5];
sp.attributes.flex = [0 1];
sp.attributes.thoro = [0 1];
sp.dominance = false;
sp.unique = false;
u = 'b_w*wait + b_f*flex + b_t*thoro';
sp.model.utility.a = u;
sp.model.utility.b = u;
sp.model.priors = struct('b_w', -0.13, 'b_f', 0.2, 'b_t', 1);
da = [2 0 0 5 0 0; 2 0 1 0 1 0; 5 0 0 5 0 1; 1 1 0 0 0 0; 5 1 0 1 0 0; 1 0 1 2 0 1; 2 1 1 1 1 1; 0 1 0 1 0 1];
db = [5 0 1 0 1 0; 0 0 0 5 1 1; 0 0 1 5 1 0; 0 1 0 5 0 1; 5 0 0 0 1 1; 5 1 1 0 0 0; 5 0 1 0 1 0; 5 1 0 0 0 1];
dc = [1 1 0 0 0 1; 0 1 0 5 0 1; 1 0 1 5 1 1; 0 1 0 2 0 1; 0 0 1 2 1 0; 5 1 1 1 0 0; 2 0 0 1 1 1; 5 0 0 2 1 1];
r = dce_evaluate(sp, da, 'Verbose', 0);
T = add(T, 'benchmark', 'Hole dcreate, design a: D-efficiency 1.3214859932', abs(1 / r.models.Derror - 1.3214859932) < 1e-8, sprintf('%.10f', 1 / r.models.Derror));
r = dce_evaluate(sp, db, 'Verbose', 0);
T = add(T, 'benchmark', 'Hole dcreate, design b: D-efficiency 4.2422926121', abs(1 / r.models.Derror - 4.2422926121) < 1e-8, sprintf('%.10f', 1 / r.models.Derror));
sp.model.utility.a = 'b_w.dummy*wait + b_f*flex + b_t*thoro';
sp.model.utility.b = sp.model.utility.a;
sp.model.priors = struct('b_w', [-0.13 -0.26 -0.65], 'b_f', 0.2, 'b_t', 1);
r = dce_evaluate(sp, dc, 'Verbose', 0);
T = add(T, 'benchmark', 'Hole dcreate, design c (dummy coded): D-efficiency 0.8952664336', abs(1 / r.models.Derror - 0.8952664336) < 1e-8, sprintf('%.10f', 1 / r.models.Derror));

% Zwerina, Huber & Kuhfeld: 3^3, 9 sets of 3, effects coding, beta = 0;
% D-error = 27^(-1/2).
sp = struct();
sp.alternatives = {'a', 'b', 'c'};
sp.rows = 9;
sp.attributes.x1 = [1 2 3];
sp.attributes.x2 = [1 2 3];
sp.attributes.x3 = [1 2 3];
sp.dominance = false;
u = 'b1.effects*x1 + b2.effects*x2 + b3.effects*x3';
sp.model.utility = struct('a', u, 'b', u, 'c', u);
z = [111 222 333; 122 233 311; 133 211 322; 213 321 132; 221 332 113; 232 313 121; 312 123 231; 323 131 212; 331 112 223];
dz = zeros(9, 9);
for i = 1:9
    for j = 1:3
        dz(i, (j - 1) * 3 + (1:3)) = [floor(z(i, j) / 100), mod(floor(z(i, j) / 10), 10), mod(z(i, j), 10)];
    end
end
r = dce_evaluate(sp, dz, 'Verbose', 0);
T = add(T, 'benchmark', 'Zwerina-Huber-Kuhfeld, effects coding, zero priors: D-error 27^(-1/2)', abs(r.models.Derror - 27^-0.5) < 1e-10, sprintf('%.8f', r.models.Derror));
T = add(T, 'benchmark', 'Zwerina-Huber-Kuhfeld: all variances 0.222', all(abs(diag(r.models.avc) - 2 / 9) < 1e-10), sprintf('%.4f', max(diag(r.models.avc))));

% =========================== 2. information matrices ==========================
[specH, VH] = hotel();
C = dd_compile(setfield(specH, 'balance', 'none')); %#ok<SFLD>
o = dd_options(struct());
D = dd_tolevels(C, VH);
Mm = C.model(1);
X = dd_X(Mm, D);
d1 = struct('R', 1, 'B', Mm.b0);
I = sum(dd_rowinfo(Mm, X, d1), 3);
H = numHess(@(b) ellMNL(X, Mm.b0, b), Mm.b0);
T = add(T, 'information', 'MNL information = minus Hessian of the expected log-likelihood', relErr(-H, I) < 1e-5, sprintf('rel. error %.1e', relErr(-H, I)));
bq = Mm.b0 .* [1.3 0.6 1.2 0.8 1.1 0.9 1]' + [0 0 0 0 0 0 0.004]';
I2 = sum(dd_rowinfo(Mm, X, struct('R', 1, 'B', bq)), 3);
H2 = numHess(@(b) ellMNL(X, bq, b), bq);
T = add(T, 'information', 'MNL information at another parameter point (with the interaction)', relErr(-H2, I2) < 1e-5, sprintf('rel. error %.1e', relErr(-H2, I2)));

% mixed logit: normal, lognormal, uniform and triangular coefficients
spM = struct();
spM.alternatives = {'a', 'b', 'sq'};
spM.rows = 6;
spM.attributes.x = [0 1 2];
spM.attributes.q = [0 1];
spM.attributes.cost = [1 2 3];
spM.balance = 'none';
spM.dominance = false;
spM.model.type = 'rp';
spM.model.utility.a = 'b_x*x + b_q*q + b_c*cost';
spM.model.utility.b = 'b_x*x + b_q*q + b_c*cost';
spM.model.utility.sq = 'asc';
spM.model.priors = struct('b_x', 0.5, 'b_q', 0.4, 'b_c', -0.6, 'asc', 0.3);
spM.model.random = struct('b_x', 'normal(0.4)', 'b_q', 'uniform(0.5)', 'b_c', '-lognormal(0.5)', 'asc', 'triangular(0.6)');
Dm = [1 1 1 3 2 3; 2 2 2 1 1 1; 3 1 3 2 2 1; 1 2 2 3 1 3; 2 1 1 1 2 2; 3 2 3 2 1 2];
Cm = dd_compile(spM);
dm = dd_draws(Cm, 1, 300, 5, 'sobol', 0);
Mx = Cm.model(1);
Xm = dd_X(Mx, Dm);
th0 = [Mx.b0; Mx.s0(Mx.ridx)];
Irp = sum(dd_rowinfo(Mx, Xm, dm), 3);
Hrp = numHess(@(th) ellRP(Mx, Xm, dm.eta, th0, th), th0);
T = add(T, 'information', 'Cross-sectional mixed logit information (four distributions)', relErr(-Hrp, Irp) < 1e-4, sprintf('rel. error %.1e', relErr(-Hrp, Irp)));

Cp = Cm;
Cp.model(1).type = 'rppanel';
dp = dd_draws(Cp, 1, 300, 5, 'sobol', 4000);
Ipan = dd_panelinfo(Cp.model(1), Xm, dp, 1, 1e6);
Hpan = numHess(@(th) ellPanel(Mx, Xm, dp.eta, th0, th), th0);
T = add(T, 'information', 'Panel mixed logit information, exact over choice sequences', relErr(-Hpan, Ipan) < 1e-4, sprintf('rel. error %.1e', relErr(-Hpan, Ipan)));
[Isim, how] = dd_panelinfo(Cp.model(1), Xm, dp, 1, 1);
dEx = det(Ipan)^(-1 / Mx.Pt);
dSim = det(Isim)^(-1 / Mx.Pt);
T = add(T, 'information', 'Panel information from 4000 simulated respondents close to the exact one', ...
    strcmp(how, 'simulated') && abs(dSim / dEx - 1) < 0.08, sprintf('D-error %.4f vs %.4f', dSim, dEx));
% a panel of one task is the cross-sectional model
I1 = zeros(Mx.Pt);
for s = 1:size(Xm, 3)
    I1 = I1 + dd_panelinfo(Cp.model(1), Xm(:, :, s), dp, 1, 1e6);
end
T = add(T, 'information', 'Panel information with one task per respondent = cross-sectional information', relErr(I1, Irp) < 1e-10, sprintf('rel. error %.1e', relErr(I1, Irp)));
% the default integration (importance sampling around the mode of each choice
% sequence, dd_panelis) against the plain simulation with very many draws
dpL = dd_draws(Cp, 1, 2^17, 6, 'sobol', 0);
dRef = det(dd_panelinfo(Cp.model(1), Xm, dpL, 1, 1e6))^(-1 / Mx.Pt);
dpI = dd_draws(Cp, 1, 16, 5, 'sobol', 4000, 128);
[Iis, ~, dgi] = dd_panelinfo(Cp.model(1), Xm, dpI, 1, 1e6);
dIs = det(Iis)^(-1 / Mx.Pt);
T = add(T, 'information', 'Panel information by importance sampling (128 draws per sequence, four distributions) = plain simulation with 131072 draws', ...
    abs(dIs / dRef - 1) < 0.02 && dgi.noise < 0.05, sprintf('D-error %.4f vs %.4f', dIs, dRef));
dIsSim = det(dd_panelinfo(Cp.model(1), Xm, dpI, 1, 1))^(-1 / Mx.Pt);
T = add(T, 'information', 'The same from 4000 simulated respondents', abs(dIsSim / dRef - 1) < 0.06, sprintf('D-error %.4f vs %.4f', dIsSim, dRef));
% a long panel: 16 tasks per respondent
spL = spM;
spL.rows = 16;
spL.model.type = 'rppanel';
spL.model.random = struct('b_x', 'normal(0.6)', 'b_q', 'normal(0.8)', 'b_c', 'normal(0.5)', 'asc', 'normal(1)');
CL = dd_compile(spL);
rsL = RandStream('mt19937ar', 'Seed', 3);
DL = [randi(rsL, 3, 16, 1) randi(rsL, 2, 16, 1) randi(rsL, 3, 16, 1) randi(rsL, 3, 16, 1) randi(rsL, 2, 16, 1) randi(rsL, 3, 16, 1)];
ML = CL.model(1);
XL = dd_X(ML, DL);
dLong = @(d) det(dd_panelinfo(ML, XL, d, 1, 1))^(-1 / ML.Pt);
dL32 = dLong(dd_draws(CL, 1, 16, 5, 'sobol', 2000, 32));
dL512 = dLong(dd_draws(CL, 1, 16, 5, 'sobol', 2000, 512));
dLplain = dLong(dd_draws(CL, 1, 250, 5, 'sobol', 2000));
dLplainMany = dLong(dd_draws(CL, 1, 2^16, 5, 'sobol', 2000));
T = add(T, 'information', 'Long panel (16 tasks): importance sampling with 32 and with 512 draws per sequence agree', ...
    abs(dL32 / dL512 - 1) < 0.03, sprintf('D-error %.4f, %.4f', dL32, dL512));
T = add(T, 'information', 'Long panel: plain simulation understates the D-error with 250 draws and approaches importance sampling with 65536', ...
    dLplain < 0.96 * dL512 && abs(dLplainMany / dL512 - 1) < 0.02, sprintf('plain %.4f (250 draws), %.4f (65536 draws); importance sampling %.4f', dLplain, dLplainMany, dL512));
% criterion with excluded parameters
It = I;
Mex = Mm;
Mex.eff = [true(6, 1); false];
Mex.Peff = 6;
Om = inv(It);
T = add(T, 'information', 'D-error of a parameter subset (nuisance parameters)', ...
    abs(dd_crit(It, Mex, 'd') - det(Om(1:6, 1:6))^(1 / 6)) < 1e-12, '');
Mex.exMode = 'known';
T = add(T, 'information', 'D-error of a parameter subset (others known)', ...
    abs(dd_crit(It, Mex, 'd') - det(inv(It(1:6, 1:6)))^(1 / 6)) < 1e-12, '');
T = add(T, 'information', 'A-error = trace of the covariance / number of parameters', abs(dd_crit(It, Mm, 'a') - trace(Om) / 7) < 1e-12, '');
A = randn(RandStream('mt19937ar', 'Seed', 3), 6, 6, 40);
A = pagemtimes(A, 'transpose', A, 'none') + eye(6);
ld = dd_logdet(A);
ldRef = arrayfun(@(i) log(det(A(:, :, i))), (1:40)');
T = add(T, 'information', 'Batched log-determinant', max(abs(ld - ldRef)) < 1e-10 && dd_logdet(zeros(3)) == -Inf, '');
% the unit of an attribute must not decide whether a model counts as identified
spU = struct();
spU.alternatives = {'a', 'b'};
spU.rows = 12;
spU.attributes.price = [1 2 3 4];
spU.attributes.q = [0 1];
spU.dominance = false;
spU.model.utility = struct('a', 'b_p*price + b_q*q', 'b', 'b_p*price + b_q*q');
spU.model.priors = struct('b_p', -0.4, 'b_q', 0.5);
VU = [1 0 3 1; 2 1 1 0; 3 0 2 1; 4 1 1 0; 1 1 4 0; 2 0 4 1; 3 1 2 0; 4 0 3 1; 1 0 2 1; 2 1 3 0; 3 1 4 0; 4 0 1 1];
rU1 = dce_evaluate(spU, VU, 'Verbose', 0);
spU.attributes.price = [1 2 3 4] * 1e6;
spU.model.priors.b_p = -0.4e-6;
rU6 = dce_evaluate(spU, VU .* [1e6 1 1e6 1], 'Verbose', 0);
T = add(T, 'information', 'A price in millions instead of units: identified, the D-error scales with the unit, the same t-ratios', ...
    rU6.models.identified && abs(rU6.models.Derror * 1e6 / rU1.models.Derror - 1) < 1e-9 && max(abs(rU6.models.tRatio ./ rU1.models.tRatio - 1)) < 1e-9, ...
    sprintf('%.6f', rU6.models.Derror * 1e6));
spU.blocks = 3;
spU.model.type = 'rppanel';
dU = zeros(1, 2);
for i = 1:2
    unit = 10^(9 * (i - 1));
    spU.attributes.price = [1 2 3 4] * unit;
    spU.model.priors.b_p = -0.4 / unit;
    spU.model.random.b_p = sprintf('normal(%.17g)', 0.3 / unit);
    dU(i) = dce_evaluate(spU, VU .* [unit 1 unit 1], 'Blocks', repelem((1:3)', 4), 'Verbose', 0).models.Derror * unit^(4 / 3);
end
T = add(T, 'information', 'The same for a panel mixed logit with a random price coefficient, price in 1e9', abs(dU(2) / dU(1) - 1) < 1e-6, sprintf('%.6f vs %.6f', dU(2), dU(1)));
spU = rmfield(spU, 'blocks');
spU.attributes = struct('income', [1 2] * 1e12, 'price', [1 2 3 4], 'q', [0 1]);
spU.scenario = {'income'};
u = 'b_i*income + b_p*price + b_q*q';
spU.model = struct('utility', struct('a', u, 'b', u), 'priors', struct('b_i', 0.3e-12, 'b_p', -0.4, 'b_q', 0.5));
rU = dce_evaluate(spU, [repmat([1; 2] * 1e12, 6, 1) VU], 'Verbose', 0);
T = add(T, 'information', 'The main effect of a scenario variable is not identified, whatever its unit', ~rU.models.identified && isinf(rU.models.Derror), '');

% Bayesian draws
spB = specH;
spB.model.priors.b_price = 'N(-0.02,0.005)';
spB.model.priors.b_pool = 'U(0.1,0.5)';
Cb = dd_compile(spB);
db1 = dd_draws(Cb, 4096, 1, 1, 'sobol', 0);
ip = find(strcmp(Cb.model(1).parNames, 'b_price'));
iq = find(strcmp(Cb.model(1).parNames, 'b_pool[1]'));
T = add(T, 'information', 'Prior draws: normal and uniform moments', ...
    abs(mean(db1.B(ip, :)) + 0.02) < 2e-5 && abs(std(db1.B(ip, :)) - 0.005) < 5e-5 && ...
    abs(mean(db1.B(iq, :)) - 0.3) < 1e-4 && min(db1.B(iq, :)) > 0.1 && max(db1.B(iq, :)) < 0.5, '');
db2 = dd_draws(Cb, 4096, 1, 1, 'sobol', 0);
T = add(T, 'information', 'Prior draws: same seed, same draws', isequal(db1.B, db2.B), '');
rB = dce_evaluate(spB, VH, 'Verbose', 0, 'EvalBayesDraws', 512);
frs = zeros(1, 512);
dbe = dd_draws(Cb, 512, 1, 2, 'sobol', 0);
for q = 1:512
    Iq = sum(dd_rowinfo(Cb.model(1), dd_X(Cb.model(1), D), struct('R', 1, 'B', dbe.B(:, q))), 3);
    frs(q) = det(Iq)^(-1 / 7);
end
T = add(T, 'information', 'Bayesian D-error = mean of the D-errors over the prior draws', abs(rB.models.Derror - mean(frs)) < 1e-12, sprintf('%.6f', rB.models.Derror));

% =========================== 3. Monte Carlo ===================================
if ~quick
    Nresp = 300;
    reps = 300;
    rsm = RandStream('mt19937ar', 'Seed', 11);
    bt = Mm.b0;
    bt(7) = 0.004;
    Itrue = sum(dd_rowinfo(Mm, X, struct('R', 1, 'B', bt)), 3);
    sePred = sqrt(diag(inv(Itrue)) / Nresp);
    est = zeros(7, reps);
    Xs = permute(X, [3 2 1]);
    dX = Xs(:, :, 1) - Xs(:, :, 2);
    p1 = 1 ./ (1 + exp(-dX * bt));
    for rr = 1:reps
        yv = rand(rsm, size(dX, 1), Nresp) < p1;
        b = zeros(7, 1);
        for it = 1:30
            pp = 1 ./ (1 + exp(-dX * b));
            g = dX' * sum(yv - pp, 2);
            Hs = Nresp * (dX' * (dX .* (pp .* (1 - pp))));
            step = Hs \ g;
            b = b + step;
            if max(abs(step)) < 1e-10, break; end
        end
        est(:, rr) = b;
    end
    ratio = std(est, 0, 2) ./ sePred;
    T = add(T, 'monte carlo', sprintf('MNL: s.d. of %d re-estimations vs predicted s.e. (N=%d)', reps, Nresp), ...
        all(ratio > 0.85 & ratio < 1.18), sprintf('ratios %.2f-%.2f', min(ratio), max(ratio)));
    T = add(T, 'monte carlo', 'MNL: estimates centred on the true parameters', ...
        all(abs(mean(est, 2) - bt) < 4 * sePred / sqrt(reps) + 0.03 * abs(bt) + 1e-4), '');
end

% =========================== 4. the search ====================================
% global optimum by enumeration: 4 tasks, 2 alternatives, three 2-level attributes
spE = struct();
spE.alternatives = {'a', 'b'};
spE.rows = 4;
spE.attributes.x1 = [0 1];
spE.attributes.x2 = [0 1];
spE.attributes.x3 = [0 1];
spE.dominance = false;
spE.unique = false;
u = 'b1*x1 + b2*x2 + b3*x3';
spE.model.utility = struct('a', u, 'b', u);
spE.model.priors = struct('b1', 0.6, 'b2', -0.4, 'b3', 0.9);
Ce = dd_compile(spE);
arr = unique(perms([1 1 2 2]), 'rows');
na = size(arr, 1);
best = Inf;
idx = cell(1, 6);
[idx{:}] = ndgrid(1:na);
allIdx = cell2mat(cellfun(@(v) v(:), idx, 'UniformOutput', false));
for i = 1:size(allIdx, 1)
    De = arr(allIdx(i, :), :)';
    Ie = sum(dd_rowinfo(Ce.model(1), dd_X(Ce.model(1), De), struct('R', 1, 'B', Ce.model(1).b0)), 3);
    f = dd_crit(Ie, Ce.model(1), 'd');
    if f < best, best = f; end
end
rE = dce_design(spE, 'Verbose', 0, 'Restarts', 20, 'Kicks', 2);
T = add(T, 'search', sprintf('Global optimum of a small problem (%d designs enumerated)', size(allIdx, 1)), ...
    abs(rE.models.Derror - best) < 1e-10, sprintf('%.6f vs %.6f', rE.models.Derror, best));

% hotel: constraints, frequencies, reproducibility, running objective
specS = specH;
specS.blocks = 3;
specS.reject = {'hotel1.price == 120 & hotel1.stars == 5', 'hotel2.price == 120 & hotel2.stars == 5'};
r1 = dce_design(specS, 'Verbose', 0, 'Restarts', 3, 'Kicks', 1);
r2 = dce_design(specS, 'Verbose', 0, 'Restarts', 3, 'Kicks', 1);
r3 = dce_design(specS, 'Verbose', 0, 'Restarts', 3, 'Kicks', 1, 'Seed', 7);
T = add(T, 'search', 'Same seed and specification give the same design', isequal(r1.design, r2.design) && r1.objective == r2.objective, '');
T = add(T, 'search', 'Another seed gives another design of similar quality', ~isequal(r1.design, r3.design) && abs(r3.objective / r1.objective - 1) < 0.03, ...
    sprintf('%.5f vs %.5f', r1.objective, r3.objective));
Vd = r1.design{:, 3:end};
T = add(T, 'search', 'Reject expressions hold in every task', ...
    ~any(Vd(:, 2) == 120 & Vd(:, 3) == 5) && ~any(Vd(:, 6) == 120 & Vd(:, 7) == 5) && r1.checks.constraintsOK, '');
T = add(T, 'search', 'Level balance is exact', all(all(r1.levelCounts(1:3, [2 3 4 6 7 8]) == 6)) && all(all(r1.levelCounts(1:2, [1 5 9]) == 9)), '');
T = add(T, 'search', 'No duplicate tasks, no dominated alternatives', isempty(r1.checks.duplicateTasks) && isempty(r1.checks.violations), '');
T = add(T, 'search', 'Blocks of equal size with every level in every block', ...
    isequal(accumarray(r1.blocks, 1)', [6 6 6]) && r1.blocking.absentAvoidable == 0, sprintf('Psi %.1f%%', r1.blocking.Psi));
re = dce_evaluate(specS, r1.design, 'Verbose', 0);
badFreq = specS;
badFreq.frequency.price.exact = [5 6 7];
rf = dce_evaluate(badFreq, r1.design, 'Verbose', 0);
short = dce_evaluate(badFreq, r1.design(1:12,:), 'Verbose', 0);
T = add(T, 'evaluation', 'Existing cards are scored against the original frequency limits, including shorter designs', ...
    re.checks.frequenciesOK && ~rf.checks.frequenciesOK && ~short.checks.frequenciesOK && isfield(rf.spec,'frequency'), '');
invalidBlock = r1.blocks;
invalidBlock(1) = NaN;
T = add(T, 'evaluation', 'Missing block labels are rejected', ...
    throws(@() dce_evaluate(specS,r1.design,'Blocks',invalidBlock,'Verbose',0),'dce:design:blocks'), '');
T = add(T, 'search', 'Evaluating the generated design returns the same D-error', abs(re.models.Derror - r1.models.Derror) < 1e-12, '');
T = add(T, 'search', 'Better than the Ngene design printed by Bliemer et al. (2026)', r1.models.Derror < 0.0462587 * 1.005, sprintf('%.5f vs 0.04626', r1.models.Derror));
Cs = dd_compile(specS);
os = dd_options(struct(), 'Restarts', 1, 'Kicks', 0);
DRs = dd_draws(Cs, 1, 1, 1, 'sobol', 0);
rs = RandStream('mrg32k3a', 'Seed', 1);
D0 = dd_initial(Cs, rs);
[Dl, fl] = dd_localsearch(Cs, D0, DRs, os, rs);
ffresh = dd_crit(sum(dd_rowinfo(Cs.model(1), dd_X(Cs.model(1), Dl), DRs), 3), Cs.model(1), 'd');
T = add(T, 'search', 'Running objective of the local search = fresh evaluation', abs(fl - ffresh) < 1e-12, sprintf('%.2e', abs(fl - ffresh)));
T = add(T, 'search', 'Random start satisfies constraints and frequencies', all(dd_rowok(Cs, D0)) && ~any(dd_dups(Cs, D0)), '');
% frequency bounds and level changes
spF = specH;
spF.frequency.price = struct('min', 4, 'max', 8);
rF = dce_design(spF, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0);
cF = rF.levelCounts(1:3, [2 6]);
T = add(T, 'search', 'Frequency bounds are respected and used', all(cF(:) >= 4 & cF(:) <= 8) && rF.models.Derror <= r1.models.Derror * 1.02, mat2str(cF'));
spA = specS;
spA.frequency.price.(specS.alternatives{1}).exact = [4 6 8];
rA = dce_design(spA, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0);
spA.frequency.price.nosuch.exact = [4 6 8];
T = add(T, 'search', 'Level counts can be set for one alternative', rA.checks.frequenciesOK && isequal(rA.levelCounts(1:3, [2 6]), [4 6; 6 6; 8 6]) && ...
    throws(@() dce_check(spA), 'dce:spec:unknownField'), mat2str(rA.levelCounts(1:3, [2 6])'));
% Bayesian search with screening equals a design that passes its own checks
rBs = dce_design(spB, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BayesDraws', 64, 'EvalBayesDraws', 256);
rBf = dce_design(spB, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BayesDraws', 64, 'EvalBayesDraws', 256, 'FullCheck', true);
T = add(T, 'search', 'Bayesian search: screening loses nothing against the full check', rBs.models.Derror <= rBf.models.Derror * 1.003, ...
    sprintf('%.5f vs %.5f', rBs.models.Derror, rBf.models.Derror));
% the bound that prunes moves, and the local optimum it leads to
w1 = zeros(1, 0);
Dr1 = dd_initial(Cs, rs);
Ia = sum(dd_rowinfo(Cs.model(1), dd_X(Cs.model(1), Dl), DRs), 3);
Ib = sum(dd_rowinfo(Cs.model(1), dd_X(Cs.model(1), Dr1), DRs), 3);
for cr = 'da'
    Gt = dd_critgrad(Ia, Cs.model(1), cr);
    slope = sum(Gt .* (Ib - Ia), 'all');
    num = (dd_crit(Ia + 1e-6 * (Ib - Ia), Cs.model(1), cr) - dd_crit(Ia - 1e-6 * (Ib - Ia), Cs.model(1), cr)) / 2e-6;
    w1 = [w1, abs(num / slope - 1), dd_crit(Ib, Cs.model(1), cr) - dd_crit(Ia, Cs.model(1), cr) - slope]; %#ok<AGROW>
end
T = add(T, 'search', 'Gradient of the D-error and A-error: equals the numerical derivative and bounds the criterion from below', ...
    all(w1([1 3]) < 1e-5) && all(w1([2 4]) >= 0), sprintf('%.1e ', w1));
better = 0;
for k = 1:Cs.K
    for a = 1:Cs.S - 1
        for b = a + 1:Cs.S
            De = Dl;
            De([a b], k) = Dl([b a], k);
            if De(a, k) ~= Dl(a, k) && all(dd_rowok(Cs, De([a b], :))) && ~any(dd_dups(Cs, De))
                fe = dd_crit(sum(dd_rowinfo(Cs.model(1), dd_X(Cs.model(1), De), DRs), 3), Cs.model(1), 'd');
                better = better + (fe < fl * (1 - 1e-8));
            end
        end
    end
end
T = add(T, 'search', 'Local search ends at a local optimum: none of all exchanges within columns lowers the D-error', better == 0, sprintf('%d better', better));
rK0 = dce_design(specS, 'Verbose', 0, 'Restarts', 3, 'Kicks', 0);
rK1 = dce_design(specS, 'Verbose', 0, 'Restarts', 3, 'Kicks', 40);
T = add(T, 'search', 'Perturbing the best starts never gives a worse design than the starts themselves', ...
    rK1.models.Derror <= rK0.models.Derror * (1 + 1e-9), sprintf('%.5f -> %.5f', rK0.models.Derror, rK1.models.Derror));
% the smooth stand-in for the median
Cm = dd_compile(spB);
Cm.model(1).stat = 'midmean';
DRm = dd_draws(Cm, 101, 1, 1, 'sobol', 0);
Ia = sum(dd_rowinfo(Cm.model(1), dd_X(Cm.model(1), dd_initial(Cm, rs)), DRm), 3);
Ib = sum(dd_rowinfo(Cm.model(1), dd_X(Cm.model(1), dd_initial(Cm, rs)), DRm), 3);
Gt = dd_critgrad(Ia, Cm.model(1), 'd');
slope = sum(Gt .* reshape(Ib - Ia, size(Gt)), 'all');
num = (dd_crit(Ia + 1e-7 * (Ib - Ia), Cm.model(1), 'd') - dd_crit(Ia - 1e-7 * (Ib - Ia), Cm.model(1), 'd')) / 2e-7;
T = add(T, 'search', 'Median over prior draws: gradient of its smooth stand-in in the search', abs(num / slope - 1) < 1e-4, sprintf('%.1e', abs(num / slope - 1)));
% two models, normalised
spT = specH;
m2 = spT.model;
m2.name = 'B';
m2.priors.b_price = -0.04;
m1 = spT.model;
m1.name = 'A';
spT = rmfield(spT, 'model');
spT.models = {m1, m2};
rT = dce_design(spT, 'Verbose', 0, 'Restarts', 3, 'Kicks', 0);
T = add(T, 'search', 'Two models: both identified, normalised objective used', ...
    all([rT.models.identified]) && rT.search.normalized && all(rT.search.reference > 0), sprintf('%.4f %.4f', rT.models.Derror));
sc = rT.search.evaluationReference;
T = add(T, 'search', 'Candidate rankings and final normalized score use the same per-model references', ...
    max(abs((rT.search.candidates.Criterion ./ sc) * rT.weights' - rT.search.candidates.Score)) < 1e-10 && ...
    abs(rT.search.evaluatedScore - sum(rT.weights .* [rT.models.criterion] ./ sc)) < 1e-10, '');
diagOnly = spT;
diagOnly.weights = [1 0];
diagOnly.models{2}.utility.hotel1 = [diagOnly.models{2}.utility.hotel1 ' + redundant'];
diagOnly.models{2}.utility.hotel2 = [diagOnly.models{2}.utility.hotel2 ' + redundant'];
rz = dce_evaluate(diagOnly,rT.design,'Verbose',0);
T = add(T,'evaluation','An unidentified zero-weight model does not contaminate the active objective', ...
    isfinite(rz.objective) && isinf(rz.models(2).criterion) && rz.objective == rz.models(1).criterion,'');
% multinomial logit + panel mixed logit, respondents answer one block
spP = struct();
spP.alternatives = {'a', 'b', 'none'};
spP.rows = 12;
spP.blocks = 2;
spP.attributes.x = [0 1 2];
spP.attributes.q = [0 1];
spP.attributes.cost = [1 2 3];
u = 'b_x.dummy*x + b_q*q + b_c*cost';
Up = struct('a', u, 'b', u, 'none', 'asc');
pm1 = struct('name', 'MNL', 'type', 'mnl', 'utility', Up, 'priors', struct('b_x', [0.3 0.6], 'b_q', 0.4, 'b_c', -0.5, 'asc', -0.5));
pm2 = struct('name', 'MXL', 'type', 'rppanel', 'utility', Up, 'priors', struct('b_x', [0.4 0.8], 'b_q', 0.5, 'b_c', -0.8, 'asc', -1), ...
    'random', struct('b_q', 'normal(0.5)', 'b_c', 'normal(0.4)', 'asc', 'normal(1)'));
spP.models = {pm1, pm2};
% (seed 4: a start for which the stage on the panel criterion finds exchanges that the validation sample confirms)
rP0 = dce_design(spP, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0, 'RandomDraws', 64, 'EvalRandomDraws', 200, 'PanelPolish', 0, 'PanelSurrogate', 'mnl', 'Seed', 4);
rP = dce_design(spP, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0, 'RandomDraws', 64, 'EvalRandomDraws', 200, 'PanelPolish', 3, 'PanelSurrogate', 'mnl', 'Seed', 4);
ps = rP.search.panelStage;
cntBlock = @(r) cell2mat(arrayfun(@(b) reshape(sort(r.design{r.blocks == b, 3:end}), 1, []), (1:2)', 'UniformOutput', false));
T = add(T, 'search', 'Panel stage: criterion evaluated per block and not worse than after the surrogate stage', ...
    strcmp(rP.models(2).method, 'exact over choice sequences') && all(ps.after <= ps.before * (1 + 1e-9) | ps.after(2) < ps.before(2)) && ...
    sum(ps.after ./ ps.before) <= 2 + 1e-9 && rP.checks.constraintsOK && isempty(rP.checks.duplicateTasks), ...
    sprintf('panel D-error %.4f -> %.4f, %d moves', ps.before(2), ps.after(2), ps.moves));
T = add(T, 'search', 'Panel stage keeps the level counts of every block', isequal(cntBlock(rP0), cntBlock(rP)) && isequal(rP0.blocks, rP.blocks), '');
spP1 = spP;
spP1.panelUnit = 'design';
rPd = dce_evaluate(spP1, rP.design, 'Verbose', 0, 'EvalPanelRespondents', 500);
T = add(T, 'search', 'Panel criterion for a respondent who answers every row (Ngene''s convention) is a different number', ...
    abs(rPd.models(2).Derror / rP.models(2).Derror - 1) > 0.005 && strcmp(rPd.models(2).method, '500 simulated respondents'), ...
    sprintf('%.4f vs %.4f by block', rPd.models(2).Derror, rP.models(2).Derror));
% Laplace approximation of the panel information
spL = spP;
spL.models = spP.models(2);
Cl = dd_compile(spL);
ol = dd_options(struct(), 'LaplaceDraws', 256);
Cls = dd_searchmodel(Cl, ol);
[DRl, Cls] = dd_draws(Cls, 1, 1, 1, 'sobol', 0);
DRx = dd_draws(Cl, 1, 1, 1, 'sobol', 500, 64);
yl = repelem([1; 2], Cl.S / 2);
rl = RandStream('mrg32k3a', 'Seed', 11);
fl2 = zeros(15, 2);
for i = 1:15
    Di = dd_initial(Cl, rl);
    fl2(i, 1) = dd_crit(dd_designinfo(Cl, 1, Di, yl, DRx, ol), Cl.model, 'd');
    Ml = Cls.model;
    Il = dd_lapdesign(Ml, dd_X(Ml, Di), DRl, {find(yl == 1), find(yl == 2)});
    Ml.lap = [];
    fl2(i, 2) = dd_crit(Il, Ml, 'd');
end
cl = corrcoef(log(fl2));
T = add(T, 'information', 'Laplace approximation of the panel information orders random designs like the exact criterion', cl(1, 2) > 0.9, ...
    sprintf('correlation %.3f, ratio of the D-errors %.2f', cl(1, 2), mean(fl2(:, 2) ./ fl2(:, 1))));
Ia = sum(dd_rowinfo(Cls.model, dd_X(Cls.model, Di), DRl), 3);
Ib = sum(dd_rowinfo(Cls.model, dd_X(Cls.model, dd_initial(Cl, rl)), DRl), 3);
Gl = dd_critgrad(Ia, Cls.model, 'd');
slope = sum(Gl .* reshape(Ib - Ia, size(Gl)), 'all');
num = (dd_crit(Ia + 1e-6 * (Ib - Ia), Cls.model, 'd') - dd_crit(Ia - 1e-6 * (Ib - Ia), Cls.model, 'd')) / 2e-6;
T = add(T, 'information', 'Gradient of the D-error under the Laplace approximation equals the numerical derivative', abs(num / slope - 1) < 1e-5, sprintf('%.1e', abs(num / slope - 1)));
rPl = dce_design(spP, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0);
T = add(T, 'search', 'Panel model searched with the Laplace approximation: at least as good as the multinomial-logit surrogate with stage 2', ...
    rPl.search.evaluatedScore <= sum([rP.models.criterion] ./ rPl.search.evaluationReference .* rPl.weights) * 1.005 && ~isempty(rPl.search.laplaceStage), ...
    sprintf('panel D-error %.4f vs %.4f', rPl.models(2).Derror, rP.models(2).Derror));

% status quo with fixed levels, a constant, and an excluded constant
spQ = struct();
spQ.alternatives = {'sq', 'a', 'b'};
spQ.rows = 12;
spQ.attributes.q = [0 1 2];
spQ.attributes.r = [0 1];
spQ.attributes.cost = [0 10 20 30];
spQ.altLevels.a.cost = [10 20 30];
spQ.altLevels.b.cost = [10 20 30];
spQ.fixed.sq = struct('q', 0, 'r', 0, 'cost', 0);
spQ.model.utility.sq = 'asc_sq + b_q.dummy*q + b_r*r + b_c*cost';
spQ.model.utility.a = 'b_q.dummy*q + b_r*r + b_c*cost';
spQ.model.utility.b = 'b_q.dummy*q + b_r*r + b_c*cost';
spQ.model.priors = struct('asc_sq', 0.3, 'b_q', [0.4 0.7], 'b_r', 0.3, 'b_c', -0.05);
spQ.reject = {'a.q == 0 & a.cost > sq.cost + 25'};
rQ = dce_design(spQ, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0);
spQ2 = spQ;
spQ2.exclude = {'asc_sq'};
rQ2 = dce_evaluate(spQ2, rQ.design, 'Verbose', 0);
Cq = dd_compile(spQ2);
T = add(T,'information','A singular model with singular nuisance information has infinite D-error', ...
    isinf(dd_crit(zeros(Cq.model.Pt),Cq.model,'d')), '');
Omq = rQ.models.avc;
T = add(T, 'search', 'Status quo with fixed levels and a constant', rQ.models.identified && numel(rQ.columns) == 6 && rQ.checks.constraintsOK, '');
T = add(T, 'search', 'Excluding the constant gives the D-error of the other parameters', ...
    abs(rQ2.models.Derror - det(Omq(2:5, 2:5))^(1 / 4)) < 1e-10 && ~rQ2.models.inCriterion(1), '');
spQ3 = rmfield(spQ, 'attributes');
spQ3.attributes.q = [0 1 2];
spQ3.attributes.cost = [0 10 20 30];
spQ3.fixed.sq = struct('q', 0, 'cost', 0);
spQ3.model.utility = struct('sq', 'asc_sq + b_q.dummy*q + b_c*cost', 'a', 'b_q.dummy*q + b_c*cost', 'b', 'b_q.dummy*q + b_c*cost');
spQ3.model.priors = struct('asc_sq', 0.3, 'b_q', [0.4 0.7], 'b_c', -0.05);
T = add(T, 'errors', 'Fewer distinct feasible tasks than rows', throws(@() dce_design(spQ3, 'Verbose', 0, 'Restarts', 1), 'dce:search:infeasible'), '');

% lognormal coefficients: where a value of the coefficient is needed, it is
% exp(m), its median, not the prior m (the mean of the underlying normal)
spLn = struct();
spLn.alternatives = {'a', 'b'};
spLn.rows = 4;
spLn.attributes.quality = [1 2 3];
spLn.attributes.cost = [1 2 3];
spLn.balance = 'none';
spLn.model.type = 'rp';
spLn.model.utility = struct('a', 'b_q*quality + b_c*cost', 'b', 'b_q*quality + b_c*cost');
spLn.model.priors = struct('b_q', -1, 'b_c', -0.5);
spLn.model.random = struct('b_q', 'lognormal(0.3)', 'b_c', 'normal(0.1)');
rLn = dce_evaluate(spLn, [3 1 1 3; 3 3 1 1; 1 3 3 1; 2 1 1 2], 'Verbose', 0, 'EvalRandomDraws', 64);
T = add(T, 'search', 'Dominance with a lognormal coefficient exp(-1 + 0.3 z): more of the attribute is better', ...
    isequal(rLn.checks.violations(:, 1)', [1 3 4]), mat2str(rLn.checks.violations(:, 1)'));
spLn.model.priors = struct('b_c', -0.5);
ckLn = dce_check(spLn);
T = add(T, 'search', 'A lognormal coefficient without a prior is not announced as an attribute that does not matter', ...
    any(contains(ckLn.notes, 'lognormal coefficient(s) b_q')) && ~any(contains(ckLn.notes, 'zero priors')), '');
spLc = struct();
spLc.alternatives = {'a', 'b', 'none'};
spLc.rows = 12;
spLc.blocks = 3;
spLc.attributes.x = [0 1 2];
spLc.attributes.cost = [10 20 30 40];
spLc.maxProb = 0.95;
spLc.model.type = 'rppanel';
spLc.model.utility = struct('a', 'b_x*x + b_c*cost', 'b', 'b_x*x + b_c*cost', 'none', 'asc');
spLc.model.priors = struct('b_x', 0.6, 'b_c', -3, 'asc', -0.5);
spLc.model.random = struct('b_x', 'normal(0.4)', 'b_c', '-lognormal(0.4)');
rLc = dce_design(spLc, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0, 'PanelPolish', 0);
T = add(T, 'search', 'Panel model with a lognormal cost coefficient -exp(-3 + 0.4 z): surrogate search and maxProb use exp(-3), its median', ...
    rLc.models.identified && rLc.checks.constraintsOK, sprintf('panel D-error %.4f', rLc.models.Derror));
Cs = dd_searchmodel(dd_compile(spLc), dd_options(struct(), 'PanelSurrogate', 'mnl'));
XLc = dd_X(Cs.model(1), dd_tolevels(Cs, [0 40 2 10; 0 10 2 40; 2 20 0 30; 1 10 2 30; 1 40 0 10]));
I = sum(dd_rowinfo(Cs.model(1), XLc, dd_draws(Cs, 1, 1, 1, 'sobol', 0)), 3);
coef = @(th) [th(1); -exp(th(2)); th(3)];
H = numHess(@(th) ellMNL(XLc, coef([0.6; -3; -0.5]), coef(th)), [0.6; -3; -0.5]);
T = add(T, 'information', 'Surrogate of a panel model: information for the mean of the normal behind a lognormal coefficient', relErr(-H, I) < 1e-5, sprintf('rel. error %.1e', relErr(-H, I)));
spLc.maxProb = 0.7;
spLc.dominance = false;
spLc.model.random.b_c = '-lognormal(1.5)';       % the mean, -exp(-3 + 1.5^2/2), is three times the median
VLc = [0 40 2 10; 0 10 2 40; 2 20 0 30];        % at the median only task 1 is above 0.7, at the mean tasks 2 and 3
rLw = dce_evaluate(spLc, VLc, 'Verbose', 0, 'Blocks', [1 2 3]);
pLw = exp([0.6 * VLc(:, 1) - exp(-3) * VLc(:, 2), 0.6 * VLc(:, 3) - exp(-3) * VLc(:, 4), -0.5 * ones(3, 1)]);
pLw = max(pLw ./ sum(pLw, 2), [], 2);
T = add(T, 'search', 'maxProb with a wide lognormal spread: probabilities at the median, not at the mean of the coefficient', ...
    isequal(find(pLw > 0.7), 1) && isequal(rLw.checks.violations, [1 5]), mat2str(pLw', 3));

% =========================== 5. Ngene, export, errors ==========================
ng = ['design' newline ';alts = hotel1*, hotel2*' newline ';rows = 18' newline ';eff = (mnl,d)' newline ...
    ';cond:' newline 'if(hotel1.purpose = 0, hotel2.purpose = 0), if(hotel1.purpose = 1, hotel2.purpose = 1)' newline ...
    ';model:' newline 'U(hotel1) = b1[-0.02] * price[120,180,240] ? price' newline ...
    ' + b2.dummy[0.4|0.7] * stars[3,5,1] + b3.dummy[0.3|0.8] * meals[1,2,0] + b4.dummy[0.3] * pool[1,0]' newline ...
    ' + b5 * price * purpose[1,0]' newline '/' newline ...
    'U(hotel2) = b1 * price + b2.dummy * stars + b3.dummy * meals + b4.dummy * pool + b5 * price * purpose' newline '$'];
sN = dce_ngene(ng);
Vn = [VH(:, 1) VH(:, 2:5) VH(:, 1) VH(:, 6:9)];
Tn = array2table(Vn, 'VariableNames', {'hotel1.purpose', 'hotel1.price', 'hotel1.stars', 'hotel1.meals', 'hotel1.pool', ...
    'hotel2.purpose', 'hotel2.price', 'hotel2.stars', 'hotel2.meals', 'hotel2.pool'});
rN = dce_evaluate(sN, Tn, 'Verbose', 0);
rH = dce_evaluate(specH, VH, 'Verbose', 0);
T = add(T, 'ngene', 'Ngene script of Bliemer et al. (2026): same D-error as the native specification', ...
    abs(rN.models.Derror - rH.models.Derror) < 1e-12 && rN.checks.constraintsOK, sprintf('%.7f', rN.models.Derror));
T = add(T, 'ngene', 'A scenario variable that the design lists in every alternative, as Ngene does', ...
    abs(dce_evaluate(specH, Tn, 'Verbose', 0).models.Derror - rH.models.Derror) < 1e-12, '');
T = add(T, 'ngene', 'Base level = last level listed; starred alternatives checked for dominance', ...
    sN.base.stars == 1 && sN.base.meals == 0 && isequal(sN.dominance, {'hotel1', 'hotel2'}) && numel(sN.reject) == 2, '');
% a star on an alternative without attributes (a status quo with a constant only) compares nothing in Ngene:
% the alternative stays out of the dominance list, and a programme that is at the base level or below it on
% every attribute is no dominated alternative (0.5.0 and 0.6.0 listed the status quo and excluded such tasks)
ngS = ['Design ;alts = sq*, a*, b* ;rows = 8 ;eff = (mnl,d) ;con ;model: U(sq) = c0[0] /' ...
    ' U(a) = bq.dummy[-0.4|-0.2] * q[2,1,0] + bc[-0.05] * cost[5,10,15] / U(b) = bq.dummy * q + bc * cost $'];
sS = dce_ngene(ngS, 'Emulate', true);
sS2 = dce_ngene(strrep(ngS, 'sq*', 'sq'), 'Emulate', true);
% in every task one programme has the better quality and the other the lower cost, and in every task one of
% them is below the base level of q and costs something: with sq in the list all eight tasks broke the rule
Ts = array2table([2 5 0 10; 1 5 0 15; 2 10 1 15; 2 5 1 10; 1 5 0 10; 0 15 2 5; 1 15 2 5; 0 15 1 10], ...
    'VariableNames', {'a.q', 'a.cost', 'b.q', 'b.cost'});
eS = dce_evaluate(sS, Ts, 'Verbose', 0);
sOld = sS; sOld.dominance = {'sq', 'a', 'b'};          % what 0.5.0 and 0.6.0 made of the script
eOld = dce_evaluate(sOld, Ts, 'Verbose', 0);
sOne = dce_ngene('Design ;alts = sq*, a, b ;rows = 8 ;eff = (mnl,d) ;model: U(sq) = c0[0] / U(a) = bc[-0.05] * cost[5,10,15] / U(b) = bc * cost $');
okS = isequal(sS.dominance, {'a', 'b'}) && isequal(sS2.dominance, {'a', 'b'}) && any(contains(sS.notes, 'sq: starred in ;alts, but its utility has no attribute')) && ...
    ~any(contains(sS2.notes, 'starred in ;alts')) && eS.checks.constraintsOK && ~eOld.checks.constraintsOK && isequal(sOne.dominance, false);
T = add(T, 'ngene', 'A star on an alternative without attributes leaves it out of the dominance check, as in Ngene (0.5.0 and 0.6.0 compared it with the designed alternatives)', ...
    okS, sprintf('dominance list %s', strjoin(sS.dominance, ', ')));
ng2 = ['Design ;alts(M1) = a, b, sq ;alts(M2) = a, b, sq ;rows = 24 ;block = 2, minmax ;bdraws = sobol(300) ;rep = 250' ...
    ' ;eff = 2*M1(mnl,d,median) + 0.5*M2(rppanel,d) ;cond: if(a.x = [1,2], a.cost <> 10)' ...
    ' ;model(M1): U(a) = c1.dummy[(n,0.2,0.1)|(u,0.1,0.5)] * x[2,1,0](8,8,8) + c2[(n,-0.03,0.01)] * cost[10,20,30](6-10,6-10,6-10) /' ...
    ' U(b) = c1.dummy * x + c2 * cost / U(sq) = c0[0.5]' ...
    ' ;model(M2): U(a) = c1.dummy[n,0.2,0.3|n,0.4,0.3] * x[2,1,0] + c2[u,-0.05,-0.01] * cost[10,20,30] /' ...
    ' U(b) = c1.dummy * x + c2 * cost / U(sq) = c0[n,0.5,(u,0.5,1.5)] $'];
s3 = dce_ngene(ng2);
okD = isequal(s3.weights, [1 1]) && ~isfield(s3, 'exclude') && ~isfield(s3, 'constants') && ~isfield(s3, 'panelUnit') && ...
    ~(isfield(s3, 'search') && isfield(s3.search, 'Normalize')) && strcmp(s3.models{1}.stat, 'median');
T = add(T, 'ngene', 'Default translation uses the toolbox conventions (constants in, respondent = block, models scaled)', okD, '');
s4 = dce_ngene(strrep(ng2, 'M1(mnl,d,median)', 'M1(mnl,d)'));
s5 = dce_ngene(strrep(ng2, 'M1(mnl,d,median)', 'M1(mnl,d)'), 'Emulate', true);
T = add(T, 'ngene', 'Bayesian priors without mean/median: averaged by default, at the prior means when emulating Ngene', ...
    strcmp(s4.models{1}.stat, 'mean') && strcmp(s5.models{1}.stat, 'fixed'), '');
s6 = dce_ngene('design ;alts = a, b ;rows = 12 ;cond: if(a.x = 1, a.z = [0,1]) ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $');
T = add(T, 'ngene', 'An attribute nested by ;cond gets frequency bounds instead of exact balance', ...
    isfield(s6, 'frequency') && isequal([s6.frequency.z.min s6.frequency.z.max], [2 6]) && ~isfield(s6.frequency, 'x'), '');
s7 = dce_ngene(['design ;alts = a, b ;rows = 18 ;eff = (mnl,d) ;cond: if(a.x = 1, a.z = 1), if(a.x = 2, a.z < 3) ' ...
    ';model: U(a) = b1[0.1] * x[1,2,3] + b2[0.1] * z[1,2,3] / U(b) = b0[0.5] $'], 'Emulate', true);
T = add(T, 'ngene', 'Emulating Ngene, attributes tied by ;cond occur as often as their allowed combinations', ...
    isequal(s7.frequency.x.a, struct('min', [3 6 9], 'max', [3 6 9])) && isequal(s7.frequency.z.a, struct('min', [9 6 3], 'max', [9 6 3])), '');
s8 = dce_ngene(['design ;alts = a, b ;rows = 18 ;eff = (mnl,d) ;cond: if(a.x = 1, a.z = 1), if(a.x = 2, a.z < 3) ' ...
    ';model: U(a) = b1[0.1] * x[1,2,3] + b2[0.1] * z[1,2,3] / U(b) = b1 * x + b2 * z $'], 'Emulate', true);
r8 = dce_design(s8, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0);
T = add(T, 'ngene', 'Conditions on one alternative leave the level counts of the others equal', ...
    isequal(accumarray(r8.design.a_x, 1)', [3 6 9]) && isequal(accumarray(r8.design.b_x, 1)', [6 6 6]) && r8.checks.frequenciesOK, '');
[s2, n2] = dce_ngene(ng2, 'Emulate', true);
okN = numel(s2.models) == 2 && isequal(s2.weights, [2 0.5]) && strcmp(s2.models{1}.stat, 'median') && ...
    strcmp(s2.models{2}.type, 'rppanel') && isequal(s2.frequency.x.exact, [8 8 8]) && isequal(s2.frequency.cost.min, [6 6 6]) && ...
    s2.blocks == 2 && isequal(s2.constants, false) && strcmp(s2.panelUnit, 'design') && ...
    strcmp(s2.reject{1}, '((a.x == 1 | a.x == 2)) & ~(a.cost ~= 10)') && abs(s2.models{2}.priors.c2 + 0.03) < 1e-12 && ...
    strcmp(s2.models{2}.random.c2, 'uniform(0.02)') && s2.search.EvalPanelRespondents == 8000 && s2.search.BayesDraws == 256;
T = add(T, 'ngene', 'Composite script: weights, statistics, priors, frequencies, constraints, constants', okN, sprintf('%d notes', numel(n2)));
C2 = dd_compile(s2);
T = add(T, 'ngene', 'Composite script compiles', C2.M == 2 && C2.model(2).Pr == 4 && C2.model(1).isBayes && all(~C2.model(1).eff(strcmp(C2.model(1).thBase, 'c0'))), '');
T = add(T, 'ngene', 'Unsupported Ngene features raise an error', ...
    throws(@() dce_ngene('design ;alts = a, b ;rows = 8 ;orth = ood ;model: U(a) = b1 * x[0,1] / U(b) = b1 * x $'), 'dce:ngene:unsupported') && ...
    throws(@() dce_ngene('design ;alts = a, b ;rows = 8 ;eff = (ecpanel,d) ;model: U(a) = b1 * x[0,1] / U(b) = b1 * x $'), 'dce:ngene:unsupported') && ...
    throws(@() dce_ngene('design ;alts = a, b ;rows = 8 ;eff = (mnl,d) ;model: U(a) = b1[0.1] * x[0,1] + s1[ec,0.5] / U(b) = b1 * x $'), 'dce:ngene:unsupported'), '');

% errors
T = add(T, 'errors', 'Unknown field', throws(@() dce_design(setfield(specH, 'row', 3), 'Verbose', 0), 'dce:spec:unknownField'), ''); %#ok<SFLD>
bad = specH;
bad.model.priors.b_stars = 0.4;
T = add(T, 'errors', 'Wrong number of priors for a dummy coded attribute', throws(@() dce_design(bad, 'Verbose', 0), 'dce:spec:priors'), '');
bad = specH;
bad.reject = {'hotel1.price > 0'};
T = add(T, 'errors', 'Constraints that cannot be met', throws(@() dce_design(bad, 'Verbose', 0, 'Restarts', 1), 'dce:search:infeasible'), '');
bad = specH;
bad.reject = {'hotel3.price > 0'};
T = add(T, 'errors', 'Constraint with an unknown name', throws(@() dce_design(bad, 'Verbose', 0), 'dce:spec:constraint'), '');
bad = specH;
bad.rows = 3;
T = add(T, 'errors', 'Too few rows for the parameters', throws(@() dce_design(bad, 'Verbose', 0), 'dce:spec:rows'), '');
bad = struct();
bad.alternatives = {'a', 'b'};
bad.rows = 12;
bad.attributes.purpose = [0 1];
bad.attributes.price = [1 2 3];
bad.scenario = {'purpose'};
bad.dominance = false;
bad.model.utility.a = 'b_price*price + b_main*purpose';
bad.model.utility.b = 'b_price*price + b_main*purpose';
T = add(T, 'errors', 'Parameter that the design cannot identify', throws(@() dce_design(bad, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0), 'dce:search:notIdentified'), '');
T = add(T, 'errors', 'Unknown option', throws(@() dce_design(specH, 'Restart', 2), 'dce:options:unknown'), '');
T = add(T, 'errors', 'Options Parallel and Verbose with a value that has no meaning', ...
    throws(@() dce_design(specH, 'Verbose', 0, 'Parallel', 'yes'), 'dce:options:value') && throws(@() dce_design(specH, 'Verbose', 'off'), 'dce:options:value'), '');
bad = spQ;
bad.altLevels.a.q = [1 2 3];
T = add(T, 'errors', 'altLevels with a level for which a dummy coded attribute has no coefficient', ...
    throws(@() dce_check(bad, 'Verbose', false), 'dce:spec:altLevels'), '');

% =========================== 6. methods, other design types, advice ============
% search method: chosen from the level-frequency rules
T = add(T, 'method', 'Exact level frequencies: exchanges within columns only', strcmp(r1.search.method, 'swap') && r1.search.rowMoves == 0, '');
rFs = dce_design(spF, 'Verbose', 0, 'Restarts', 3, 'Kicks', 0, 'Method', 'swap');
rFb = dce_design(spF, 'Verbose', 0, 'Restarts', 3, 'Kicks', 0);
T = add(T, 'method', 'Frequency bounds: row exchange is added and does not end worse than exchanges alone', ...
    strcmp(rFb.search.method, 'both') && rFb.search.candidatePool > 0 && rFb.models.Derror <= rFs.models.Derror * (1 + 1e-9), ...
    sprintf('%.5f vs %.5f, %d task replacements', rFb.models.Derror, rFs.models.Derror, rFb.search.rowMoves));
spN = specH;
spN.balance = 'none';
rNb = dce_design(spN, 'Verbose', 0, 'Restarts', 3, 'Kicks', 0);
T = add(T, 'method', 'No level balance: lower D-error than with exact balance, constraints kept', ...
    rNb.models.Derror < r1.models.Derror && rNb.checks.constraintsOK && isempty(rNb.checks.duplicateTasks), sprintf('%.5f', rNb.models.Derror));
% exhaustive search on a small problem, and the default search against it
spX = struct();
spX.alternatives = {'a', 'b'};
spX.rows = 5;
spX.attributes.x1 = [0 1];
spX.attributes.x2 = [0 1 2];
spX.dominance = false;
spX.model.utility = struct('a', 'b1*x1 + b2*x2', 'b', 'b1*x1 + b2*x2');
spX.model.priors = struct('b1', 0.5, 'b2', -0.4);
rXe = dce_design(spX, 'Verbose', 0, 'Method', 'exhaustive');
rXs = dce_design(spX, 'Verbose', 0);
T = add(T, 'method', sprintf('Exhaustive search (%d designs) and the default search reach the same optimum', rXe.search.exhaustive.designs), ...
    abs(rXe.objective - rXs.objective) < 1e-10 && rXe.checks.frequenciesOK, sprintf('%.6f vs %.6f', rXe.objective, rXs.objective));
T = add(T, 'method', 'Exhaustive search refuses a problem that is too large', throws(@() dce_design(specH, 'Verbose', 0, 'Method', 'exhaustive'), 'dce:search:exhaustive'), '');
% constants switch
spC = spQ;
spC.constants = false;
rC = dce_evaluate(spC, rQ.design, 'Verbose', 0);
T = add(T, 'method', 'spec.constants = false leaves the constants out of the criterion', ...
    abs(rC.models.Derror - rQ2.models.Derror) < 1e-12 && ~rC.models.inCriterion(1) && all(rQ.models.inCriterion), '');
% full factorial
rFull = dce_full(spE, 'Verbose', 0, 'Constraints', false);
spE2 = spE;
spE2.dominance = 'auto';
spE2.unique = true;
rFeas = dce_full(spE2, 'Verbose', 0);
bt = [0.6 -0.4 0.9];
[q1, q2, q3, q4, q5, q6] = ndgrid(0:1);
pa = [q1(:) q2(:) q3(:)];
pb = [q4(:) q5(:) q6(:)];
du = (pa - pb) .* bt;
keepTask = ~(all(du >= 0, 2) | all(du <= 0, 2));
T = add(T, 'designs', 'Full factorial: all 64 tasks; feasible and distinct ones counted independently', ...
    rFull.rows == 64 && rFeas.rows == nnz(keepTask) / 2 && rFeas.checks.constraintsOK, sprintf('%d feasible distinct', rFeas.rows));
rFr1 = dce_full(spE2, 'Verbose', 0, 'Rows', 6);
rFr2 = dce_design(setfield(setfield(spE2, 'type', 'full'), 'rows', 6), 'Verbose', 0); %#ok<SFLD>
T = add(T, 'designs', 'Random fraction of the full factorial is reproducible, also through spec.type', ...
    rFr1.rows == 6 && isequal(rFr1.design, rFr2.design) && all(ismember(rFr1.levels, rFeas.levels, 'rows')), '');
% orthogonal arrays
rso = RandStream('mt19937ar', 'Seed', 5);
oaCases = {8, 2 * ones(1, 7); 9, 3 * ones(1, 4); 16, 4 * ones(1, 5); 12, 2 * ones(1, 11); 18, [2 3 3 3 3 3 3 3]; 36, [3 3 3 3 2 2]};
okOA = true;
txt = '';
for i = 1:size(oaCases, 1)
    [Ao, isOA] = dd_oa(oaCases{i, 1}, oaCases{i, 2}, 30, rso);
    okOA = okOA && isOA && isequal(size(Ao), [oaCases{i, 1} numel(oaCases{i, 2})]);
    txt = [txt sprintf('L%d:%d ', oaCases{i, 1}, isOA)]; %#ok<AGROW>
end
T = add(T, 'designs', 'Orthogonal arrays found: L8, L9, L16, L12 (2^11), L18 (2 x 3^7), L36 (3^4 x 2^2)', okOA, strtrim(txt));
spO = struct();
spO.alternatives = {'a', 'b'};
spO.rows = 12;
spO.attributes.x1 = [0 1 2];
spO.attributes.x2 = [1 2 3];
spO.attributes.x3 = [0 1];
spO.dominance = false;
spO.model.utility = struct('a', 'b1*x1 + b2*x2 + b3*x3', 'b', 'b1*x1 + b2*x2 + b3*x3');
spO.model.priors = struct('b1', 0.3, 'b2', -0.2, 'b3', 0.5);
rO = dce_orthogonal(spO, 'Verbose', 0);
crO = abs(rO.correlations - eye(6));
T = add(T, 'designs', 'Simultaneous orthogonal design: all columns uncorrelated and balanced, rows raised to 36', ...
    rO.search.orthogonal && rO.rows == 36 && max(crO(:)) < 1e-12 && all(all(rO.levelCounts(1:3, [1 2 4 5]) == 12)) && rO.models.identified, ...
    sprintf('%d rows, D-error %.4f', rO.rows, rO.models.Derror));
rOs = dce_orthogonal(spO, 'Verbose', 0, 'Type', 'sequential');
crS = abs(rOs.correlations);
T = add(T, 'designs', 'Sequential orthogonal design: uncorrelated within each alternative, 18 rows', ...
    rOs.search.orthogonal && rOs.rows == 18 && max(max(crS(1:3, 1:3) - eye(3))) < 1e-12 && max(max(crS(4:6, 4:6) - eye(3))) < 1e-12 && rOs.models.identified, ...
    sprintf('D-error %.4f', rOs.models.Derror));
spOm = spO;
spOm.model.type = 'rp';
spOm.model.random = struct('b1', 'normal(0.2)');
rOm = dce_orthogonal(spOm, 'Verbose', 0, 'Type', 'sequential', 'Orders', 20);
T = add(T, 'designs', 'Sequential orthogonal design when the first model is a mixed logit', ...
    rOm.search.orthogonal && rOm.rows == 18 && rOm.models.identified, sprintf('D-error %.4f', rOm.models.Derror));
T = add(T, 'errors', 'Orthogonal design: MaxRows below the smallest suitable number of rows', ...
    throws(@() dce_orthogonal(spO, 'Verbose', 0, 'MaxRows', 12), 'dce:orthogonal:rows'), '');
T = add(T, 'errors', 'Impossible values of the options that dce_orthogonal, dce_full, dce_evaluate and dce_check read themselves', ...
    throws(@() dce_orthogonal(spO, 'Verbose', 0, 'Tries', 0), 'dce:options:value') && ...
    throws(@() dce_orthogonal(spO, 'Verbose', 0, 'Type', 'sequential', 'Orders', 0), 'dce:options:value') && ...
    throws(@() dce_orthogonal(spO, 'Type'), 'dce:options:type') && ...
    throws(@() dce_full(spE2, 'Verbose', 0, 'Constraints', 'no'), 'dce:options:value') && ...
    throws(@() dce_full(spE2, 'Verbose', 0, 'MaxRows', 'x'), 'dce:options:value') && ...
    throws(@() dce_evaluate(spE, zeros(4, 6), 'Blocks'), 'dce:options:type') && ...
    throws(@() dce_check(spE, 'Verbose', 'off'), 'dce:options:value'), '');
spOb = spO;
spOb.blocks = 2;
spOb.type = 'orthogonal';
rOb = dce_design(spOb, 'Verbose', 0);
T = add(T, 'designs', 'Orthogonal design with blocks as a column of the array: every block perfectly balanced', ...
    rOb.search.blockInArray && abs(rOb.blocking.Psi - 100) < 1e-9 && isequal(accumarray(rOb.blocks, 1)', [18 18]), '');
rEff = dce_design(setfield(spO, 'rows', 36), 'Verbose', 0, 'Restarts', 3, 'Kicks', 0); %#ok<SFLD>
T = add(T, 'designs', 'Efficient design of the same size has a lower D-error than the orthogonal one', rEff.models.Derror < rO.models.Derror, ...
    sprintf('%.4f vs %.4f', rEff.models.Derror, rO.models.Derror));
sF = dce_ngene('design ;alts = a, b ;rows = all ;fact ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $');
sO = dce_ngene('design ;alts = a, b ;rows = 18 ;orth = seq ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $');
T = add(T, 'designs', 'Ngene ;fact and ;orth are translated', strcmp(sF.type, 'full') && ~isfield(sF, 'rows') && strcmp(sO.type, 'orthogonal-sequential'), '');
% advice
aH = dce_advise(specS);
a20 = dce_advise(setfield(specH, 'rows', 20)); %#ok<SFLD>
a9 = dce_advise(setfield(setfield(specH, 'rows', 18), 'blocks', 9)); %#ok<SFLD>
T = add(T, 'advice', 'Size of the problem and the time an exhaustive search would take', ...
    any(strcmp(aH.topic, 'size')) && contains(aH.text{find(strcmp(aH.topic, 'size'), 1)}, 'possible designs'), '');
T = add(T, 'advice', 'Rows that cannot balance a 3-level attribute: nearest numbers that can', ...
    any(strcmp(a20.topic, 'rows') & contains(a20.text, 'multiple of 6') & contains(a20.text, '18 or 24')), '');
T = add(T, 'advice', 'Blocks of two tasks: every level cannot appear, fewer blocks suggested', ...
    any(strcmp(a9.topic, 'blocks') & strcmp(a9.level, 'warning')) && any(strcmp(a9.topic, 'blocks') & contains(a9.text, 'Fewer blocks')), '');
aR = struct2table(r1.advice);
ie = find(strcmp(aR.topic, 'efficiency'), 1);
tk = regexp(aR.text{ie}, 'at least ([\d\.]+)%', 'tokens', 'once');
T = add(T, 'advice', 'Lower bound on the D-error of any design, and the design''s efficiency against it', ...
    ~isempty(ie) && str2double(tk{1}) > 80 && str2double(tk{1}) <= 100, sprintf('at least %s%% efficient', tk{1}));
T = add(T, 'advice', 'Sample size, search method and agreement of the starts are reported', ...
    any(strcmp(aR.topic, 'parameters')) && any(strcmp(aR.topic, 'search') & contains(aR.text, 'Search method')), '');
spZ = specH;
spZ.model = rmfield(spZ.model, 'priors');
spZ.dominance = false;
aZ = dce_advise(spZ);
T = add(T, 'advice', 'All priors zero: warning', any(strcmp(aZ.topic, 'priors') & strcmp(aZ.level, 'warning')), '');

% =========================== 7. rules, counts and remarks =====================
% dominance: an attribute that is fixed counts like the others
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 6;
spG.attributes = struct('q', [0 1 2], 'cost', [1 2 3 4], 'dist', [5 10]);
spG.fixed = struct('a', struct('dist', 5), 'b', struct('dist', 10));
u = 'b_q*q + b_c*cost + b_d*dist';
spG.model.utility = struct('a', u, 'b', u);
spG.model.priors = struct('b_q', 0.5, 'b_c', -0.4, 'b_d', -0.1);
Cg = dd_compile(spG);
[Dg, Vg] = allTasks(Cg);                         % a.q, a.cost, b.q, b.cost; b is farther away, so only a can dominate
worse = Vg(:, 1) >= Vg(:, 3) & Vg(:, 2) <= Vg(:, 4);
T = add(T, 'rules', 'Dominance: an attribute fixed at different levels in two alternatives counts, and they are no mirror images', ...
    isequal(dd_rowok(Cg, Dg), ~worse) && isempty(Cg.mirrorPairs), sprintf('%d of %d tasks excluded', nnz(~dd_rowok(Cg, Dg)), numel(worse)));
spG.fixed = struct('b', struct('q', 1, 'dist', 5));
spG.dominance = {'a', 'b'};
u = 'b_q.dummy*q + b_c*cost + b_d*dist';
spG.model.utility = struct('a', u, 'b', u);
spG.model.priors.b_q = [0.3 0.7];
spG.attributes.dist = 5;
Cg = dd_compile(spG);
[Dg, Vg] = allTasks(Cg);                         % a.q, a.cost, b.cost
du = [reshape([0 0.3 0.7], [], 1), zeros(3, 1)];
du = [du(Vg(:, 1) + 1, 1) - 0.3, -0.4 * (Vg(:, 2) - Vg(:, 3))];
T = add(T, 'rules', 'Dominance between listed alternatives: an attribute that varies in one and is fixed in the other', ...
    isequal(dd_rowok(Cg, Dg), ~(all(du >= -1e-12, 2) | all(du <= 1e-12, 2))), '');
spG = rmfield(spG, 'fixed');
spG.attributes = struct('cost', [1 2 3 4], 'wait', [0 5 10], 'seat', [1 0]);
spG.model.utility = struct('a', 'b_c*cost + b_s.dummy*seat', 'b', 'b_c*cost + b_w*wait');
spG.model.priors = struct('b_c', -0.4, 'b_s', -0.2, 'b_w', -0.1);
Cg = dd_compile(spG);
[Dg, Vg] = allTasks(Cg);                         % a.cost, a.seat, b.cost, b.wait
du = [-0.4 * (Vg(:, 1) - Vg(:, 3)), -0.2 * (Vg(:, 2) == 0), 0.1 * Vg(:, 4)];
T = add(T, 'rules', 'Dominance between listed alternatives: an attribute that only one has adds nothing to the utility of the other, and a note says so', ...
    isequal(dd_rowok(Cg, Dg), ~(all(du >= -1e-12, 2) | all(du <= 1e-12, 2))) && isempty(Cg.mirrorPairs) && ...
    any(contains(Cg.notes, 'only one of a and b has wait, seat')), sprintf('%d of %d tasks excluded', nnz(~dd_rowok(Cg, Dg)), size(Dg, 1)));
spG = rmfield(spG, {'model', 'dominance'});
spG.attributes = struct('x', [0 1 2], 'z', [0 1]);
spG.models = {struct('utility', struct('a', 'b*x', 'b', 'b*x'), 'priors', struct('b', 0.5)), ...
    struct('utility', struct('a', 'b*x + g*z', 'b', 'b*x + g*z'), 'priors', struct('b', 0.5, 'g', 0.2))};
Cg = dd_compile(spG);
[Dg, Vg] = allTasks(Cg);                         % a.x, a.z, b.x, b.z
T = add(T, 'rules', 'Dominance: tasks that differ on an attribute of the second model only are never excluded', ...
    isequal(dd_rowok(Cg, Dg), Vg(:, 2) ~= Vg(:, 4)), '');

% constraints with products and ratios of attributes
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 6;
spG.attributes = struct('cost', [10 20 30], 'size', [1 2 4]);
spG.dominance = false;
spG.model.utility = struct('a', 'b_c*cost + b_s*size', 'b', 'b_c*cost + b_s*size');
spG.model.priors = struct('b_c', -0.05, 'b_s', 0.3);
[Dg, Vg] = allTasks(dd_compile(spG));            % a.cost, a.size, b.cost, b.size
rules = {'a.cost / a.size > 10', Vg(:, 1) ./ Vg(:, 2) > 10
    'a.cost * a.size > 40', Vg(:, 1) .* Vg(:, 2) > 40
    '100 / a.cost > 5', 100 ./ Vg(:, 1) > 5
    'a.cost / a.size * b.size > b.cost', Vg(:, 1) ./ Vg(:, 2) .* Vg(:, 4) > Vg(:, 3)
    'a.cost.*2 - b.cost./b.size >= 1.*30', Vg(:, 1) * 2 - Vg(:, 3) ./ Vg(:, 4) >= 30};
ok = false(size(rules, 1), 1);
for i = 1:size(rules, 1)
    spG.reject = rules(i, 1);
    ok(i) = isequal(dd_rowok(dd_compile(spG), Dg), ~rules{i, 2});
end
T = add(T, 'rules', 'Products and ratios of attributes in constraints are evaluated task by task', all(ok), mat2str(ok'));

bad = {'10 <= a.cost <= 20', 'a.size == 1 | (a.cost > b.cost > 10)', 'a.size == b.size == 2'};
okR = {'(a.cost > b.cost) == (a.size > b.size)', 'min(a.cost, b.cost) < 20 & max(a.size, b.size) >= 2', '~(abs(a.cost - b.cost) <= 10) | a.size ~= 1'};
isBad = @(r) throws(@() dd_compile(setfield(spG, 'reject', {r})), 'dce:spec:constraint'); %#ok<SFLD>
T = add(T, 'errors', 'Two comparisons in a row in a constraint are refused: MATLAB does not read them as a range', ...
    all(cellfun(isBad, bad)) && ~any(cellfun(isBad, okR)), '');

% levels given as a range
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 10;
spG.attributes.fee = 0.1:0.1:0.5;                % holds 0.30000000000000004
spG.attributes.change = -0.3:0.1:0.5;            % holds 5.55e-17
spG.attributes.share = [0 1/3 2/3 1];
spG.fixed.b.change = spG.attributes.change(4);
spG.base.fee = spG.attributes.fee(3);
spG.dominance = false;
spG.model.utility = struct('a', 'f.dummy*fee + c*change + s*share', 'b', 'f.dummy*fee + c*change + s*share');
spG.reject = {'a.fee == 0.3', 'a.share == 1/3', 'a.change < b.change'};
Cg = dd_compile(spG);
[Dg, Vg] = allTasks(Cg);                         % a.fee, a.change, a.share, b.fee, b.share
T = add(T, 'rules', 'Levels of a range are the decimals they stand for (0.3 in 0.1:0.1:0.5), other levels stay as they are', ...
    isequal(Cg.levels{1}, [0.1 0.2 0.3 0.4 0.5]) && isequal(Cg.levels{2}, [-0.3 -0.2 -0.1 0 0.1 0.2 0.3 0.4 0.5]) && ...
    isequal(Cg.levels{3}, [0 1/3 2/3 1]) && Cg.base.fee == 0.3 && Cg.fixed.b.change == 0, '');
T = add(T, 'rules', 'Constraints on such levels hold', isequal(dd_rowok(Cg, Dg), ~(Dg(:, 1) == 3 | Dg(:, 3) == 2 | Dg(:, 2) < 4)), '');
spG.reject = {sprintf('a.fee == %.17g', spG.attributes.fee(3)), 'abs(a.fee - 0.5) < 1e-10', 'a.share == 0.33333333333333331'};
T = add(T, 'rules', 'So do constraints written with the value that the range holds (0.30000000000000004); other numbers stay as written', ...
    isequal(dd_rowok(dd_compile(spG), Dg), ~(Dg(:, 1) == 3 | Dg(:, 1) == 5 | Dg(:, 3) == 2)), '');
sN = dce_ngene('design ;alts = a, b ;rows = 11 ;alg = mfederov ;reject: a.x = 0.3 ;model: U(a) = b1[0.4] * x[0:1:0.1] / U(b) = b1 * x $');
Cg = dd_compile(sN);
T = add(T, 'ngene', 'A constraint on a level of an Ngene range x[0:1:0.1] holds', nnz(~dd_rowok(Cg, allTasks(Cg))) == 11, '');

% Ngene constraints: 'and' and 'or' from left to right, a set after a sum
sN = dce_ngene(['design ;alts = a, b ;rows = 12 ;alg = mfederov ;reject: a.x = 1 or a.x = 2 and a.c > 10, a.x + b.x = [3,4], ' ...
    'a.x = 0 and b.x = 0 or a.c <> [20,30] and b.c = 10 or b.c = 30 ;model: U(a) = b1[0.3] * x[0,1,2] + b2[-0.05] * c[10,20,30] / U(b) = b1 * x + b2 * c $']);
want = {'(a.x == 1 | a.x == 2) & a.c > 10'; '(a.x + b.x == 3 | a.x + b.x == 4)'; ...
    '(a.x == 0 & b.x == 0 | (a.c ~= 20 & a.c ~= 30)) & b.c == 10 | b.c == 30'};
Cg = dd_compile(sN);
[Dg, Vg] = allTasks(Cg);                         % a.x, a.c, b.x, b.c
bad = ismember(Vg(:, 1), [1 2]) & Vg(:, 2) > 10 | ismember(Vg(:, 1) + Vg(:, 3), [3 4]) | ...
    ((Vg(:, 1) == 0 & Vg(:, 3) == 0) | Vg(:, 2) == 10) & Vg(:, 4) == 10 | Vg(:, 4) == 30;
T = add(T, 'ngene', 'Constraints that mix and / or are read from left to right, and a set belongs to the whole sum before it', ...
    isequal(sN.reject(:), want) && isequal(dd_rowok(Cg, Dg), ~bad), '');

% excluded parameters that are treated as known
spK = spQ2;
spK.excludeMode = 'known';
rK = dce_evaluate(spK, rQ.design, 'Verbose', 0);
Ik = rQ.models.information(2:5, 2:5);
T = add(T, 'evaluation', 'excludeMode known: standard errors and sample sizes of the other parameters given the known one', ...
    isnan(rK.models.se(1)) && max(abs(rK.models.se(2:5) ./ sqrt(diag(inv(Ik))) - 1)) < 1e-10 && all(rK.models.se(2:5) <= rQ2.models.se(2:5)) && ...
    abs(rK.models.Derror - det(rK.models.avc(2:5, 2:5))^(1 / 4)) < 1e-12 && contains(dce_report(rK), 'asc_sq (known)'), '');
spK = struct();
spK.alternatives = {'a', 'b'};
spK.rows = 4;
spK.attributes = struct('purpose', [0 1], 'price', [1 2 3]);
spK.scenario = {'purpose'};
spK.dominance = false;
spK.model.utility = struct('a', 'b_price*price + b_main*purpose', 'b', 'b_price*price + b_main*purpose');
spK.model.priors = struct('b_price', -0.4, 'b_main', 0.2);
spK.exclude = {'b_main'};                        % the main effect of a scenario variable, which no design identifies
spK.excludeMode = 'known';
rK = dce_evaluate(spK, [0 1 3; 1 2 1; 0 3 2; 1 1 2], 'Verbose', 0);
T = add(T, 'evaluation', 'excludeMode known: a known parameter without information does not make the model unidentified', ...
    rK.models.identified && isfinite(rK.models.Derror) && isequal(isfinite(rK.models.se), [true; false]), '');

% blocks of a sequential orthogonal design
spOs = spO;
spOs.type = 'orthogonal-sequential';
spOs.blocks = 3;
rSb = dce_design(spOs, 'Verbose', 0, 'Orders', 20);
crS = abs(rSb.correlations);
T = add(T, 'designs', 'Sequential orthogonal design with blocks in the array: every block balanced in every alternative', ...
    rSb.search.blockInArray && rSb.rows == 18 && abs(rSb.blocking.Psi - 100) < 1e-9 && rSb.blocking.absentLevels == 0 && ...
    max(max(crS(1:3, 1:3) - eye(3))) < 1e-12 && max(max(crS(4:6, 4:6) - eye(3))) < 1e-12, sprintf('Psi %.1f%%, D-error %.4f', rSb.blocking.Psi, rSb.models.Derror));

spOs = struct();                                 % 8 rows in 2 blocks: the order with the fewest dominated tasks does not identify the model
spOs.type = 'orthogonal-sequential';
spOs.alternatives = {'a', 'b'};
spOs.rows = 8;
spOs.blocks = 2;
spOs.attributes = struct('x1', [0 1], 'x2', [0 1], 'x3', [0 1]);
spOs.model.utility = struct('a', 'b1*x1 + b2*x2 + b3*x3', 'b', 'b1*x1 + b2*x2 + b3*x3');
spOs.model.priors = struct('b1', 0.4, 'b2', -0.3, 'b3', 0.5);
idS = arrayfun(@(s) dce_design(spOs, 'Verbose', 0, 'Orders', 100, 'Seed', s).models.identified, 1:5);
T = add(T, 'designs', 'Sequential orthogonal design: a row order that identifies the model comes before one with fewer dominated tasks', all(idS), mat2str(idS));

% number of respondents when a respondent answers every row
txt = dce_report(rPd);
ad = {rPd.advice(strcmp({rPd.advice.topic}, 'parameters')).text};
ad = ad{find(contains(ad, 'Model MXL'), 1)};
nMax = max(rPd.models(2).Sestimate);
T = add(T, 'evaluation', 'panelUnit design: N counts respondents who answer all rows and is not multiplied by the blocks', ...
    contains(txt, 'N counts respondents who answer all 12 rows') && numel(strfind(txt, 'multiply by 2 for respondents')) == 1 && ...
    contains(ad, sprintf('%.0f respondents answering all 12 rows', nMax)), sprintf('%.0f respondents', nMax));

% starts that cannot be built are left out; a valid starting design is always used
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 4;
spG.attributes.x = [0 1 2 3];
spG.dominance = false;
spG.model.utility = struct('a', 'b1*x', 'b', 'b1*x');
spG.model.priors.b1 = 0.4;
Cx = dd_compile(spG);
Dx = dd_tolevels(Cx, [0 1; 1 2; 2 3; 3 0]);
Cx.rejectFun = {@(D, LV) true(size(D, 1), 1)};   % no random start can be built any more
ox = dd_options(struct(), 'Restarts', 2, 'Kicks', 0);
DRx = dd_draws(Cx, 1, 1, 1, 'sobol', 0);
[cx, ~, nx] = dd_search(Cx, DRx, ox, Dx, [], []);
T = add(T, 'search', 'Random starts that cannot be built are left out; an error only when there is no other', ...
    isscalar(cx) && isequal(cx.D, Dx) && nx == 1 && throws(@() dd_search(Cx, DRx, setfield(ox, 'Restarts', 1), [], [], []), 'dce:search:infeasible'), ''); %#ok<SFLD>
spG = struct();
spG.alternatives = {'a', 'b', 'c'};
spG.rows = 4;
spG.attributes = struct('x', [0 1 2 3], 'y', [0 1 2 3], 'z', [0 1 2 3]);
spG.dominance = false;
u = 'b1*x + b2*y + b3*z';
spG.model.utility = struct('a', u, 'b', u, 'c', u);
spG.model.priors = struct('b1', 0.3, 'b2', -0.2, 'b3', 0.1);
Vx = [0 1 2 1 3 0 3 0 1; 1 3 0 0 2 3 2 1 3; 2 0 3 3 1 1 0 2 0; 3 2 1 2 0 2 1 3 2];
cols = {'a.x', 'a.y', 'a.z', 'b.x', 'b.y', 'b.z', 'c.x', 'c.y', 'c.z'};
one = @(v) strjoin(arrayfun(@(k) sprintf('%s == %d', cols{k}, v(k)), 1:9, 'UniformOutput', false), ' & ');
spG.require = {strjoin(arrayfun(@(s) ['(' one(Vx(s, :)) ')'], 1:4, 'UniformOutput', false), ' | ')};
rG = dce_design(spG, 'Verbose', 0, 'Start', Vx);
T = add(T, 'search', 'Feasible tasks too rare to be found at random (4 of 262144): the search starts from the given design', ...
    isequal(sortrows(rG.design{:, 3:end}), Vx) && rG.search.starts == 1 && any(contains(rG.notes, 'starts from the given design only')) && ...
    throws(@() dce_design(spG, 'Verbose', 0), 'dce:search:infeasible'), '');

% parameters and observations: a panel model needs fewer rows
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 3;
spG.attributes = struct('x', [0 1 2], 'c', [1 2 3]);
spG.balance = 'none';
spG.dominance = false;
spG.model.type = 'rppanel';
spG.model.utility = struct('a', 'b1*x + b2*c', 'b', 'b1*x + b2*c');
spG.model.priors = struct('b1', 0.5, 'b2', -0.4);
spG.model.random = struct('b1', 'normal(1)', 'b2', 'normal(0.8)');
rG = dce_evaluate(spG, [2 3 0 1; 1 1 0 3; 2 2 1 3], 'Verbose', 0);
Cg = dd_compile(spG);
IG = dd_panelinfo(Cg.model(1), dd_X(Cg.model(1), dd_tolevels(Cg, rG.design)), dd_draws(Cg, 1, 2^15, 3, 'sobol', 0), 1, 1e6);
T = add(T, 'evaluation', 'Three binary choices per respondent identify a panel model with four parameters', ...
    rG.models.identified && abs(rG.models.Derror / det(IG)^(-1 / 4) - 1) < 0.05, sprintf('D-error %.4f vs %.4f by plain simulation', rG.models.Derror, det(IG)^(-1 / 4)));
T = add(T, 'errors', 'Too few rows for a panel model: two binary choices have three independent probabilities', ...
    throws(@() dce_evaluate(spG, [2 3 0 1; 1 1 0 3], 'Verbose', 0), 'dce:spec:rows'), '');
sp5 = spG;                                       % ten parameters, six rows in three blocks: 3 + 3 + 3 free probabilities, or 15 + 1 + 1
sp5.rows = 6;
sp5.blocks = 3;
sp5.attributes = struct('x1', [0 1 2], 'x2', [0 1 2], 'x3', [0 1 2], 'x4', [0 1 2], 'x5', [0 1 2]);
u = 'b1*x1 + b2*x2 + b3*x3 + b4*x4 + b5*x5';
sp5.model.utility = struct('a', u, 'b', u);
sp5.model.priors = struct('b1', 0.5, 'b2', -0.4, 'b3', 0.3, 'b4', 0.2, 'b5', -0.3);
sp5.model.random = struct('b1', 'normal(1)', 'b2', 'normal(1)', 'b3', 'normal(1)', 'b4', 'normal(1)', 'b5', 'normal(1)');
V5 = [eye(5) 2 * circshift(eye(5), 2); 1 2 0 1 2, 0 1 2 2 1];
T = add(T, 'errors', 'The blocks of a design to evaluate decide whether a panel model has too many parameters', ...
    throws(@() dce_evaluate(sp5, V5, 'Blocks', [1 1 2 2 3 3], 'Verbose', 0), 'dce:spec:rows') && ...
    dce_evaluate(sp5, V5, 'Blocks', [1 1 1 1 2 3], 'Verbose', 0).rows == 6 && throws(@() dce_design(sp5, 'Verbose', 0), 'dce:spec:rows'), '');
rG = dce_design(spG, 'Verbose', 0, 'Restarts', 2, 'Kicks', 0, 'PanelPolish', 1);
spG.model = rmfield(setfield(spG.model, 'type', 'mnl'), 'random'); %#ok<SFLD>
spG.model.utility.a = 'asc + b1*x + b2*c + b3*c*c';
spG.model.utility.b = 'b1*x + b2*c + b3*c*c';
spG.exclude = {'b3'};
spG.excludeMode = 'known';
rK = dce_evaluate(spG, [2 3 0 1; 1 1 0 3; 2 2 1 3], 'Verbose', 0);
spG.excludeMode = 'nuisance';
T = add(T, 'evaluation', 'Such a panel design can be generated; parameters that are known do not count', rG.models.identified && rK.models.identified && ...
    throws(@() dce_evaluate(spG, [2 3 0 1; 1 1 0 3; 2 2 1 3], 'Verbose', 0), 'dce:spec:rows'), '');
T = add(T, 'designs', 'dce_check accepts an orthogonal design whose rows (a lower bound) are fewer than its parameters', ...
    dce_check(setfield(setfield(spO, 'type', 'orthogonal'), 'rows', 2)).rows == 2, ''); %#ok<SFLD>

% random parameters in a script for a multinomial logit design
[sN, nt] = dce_ngene('design ;alts = a, b ;rows = 12 ;eff = (mnl,d) ;model: U(a) = b1[n,0.4,0.3] * x[0,1,2] / U(b) = b1 * x $');
T = add(T, 'ngene', 'Random parameters in a script for an mnl design enter with their means, and a note says so', ...
    sN.model.priors.b1 == 0.4 && ~isfield(sN.model, 'random') && any(contains(nt, 'random parameters enter with their means')), '');

% a parameter with two priors
[sN, nt] = dce_ngene('design ;alts = a, b ;rows = 12 ;eff = (mnl,d) ;model: U(a) = b1[0.6] * x[0,1,2] + b2[-0.5] * c[1,2,3] / U(b) = b1[ 0.6 ] * x + b2[-0.05] * c $');
T = add(T, 'ngene', 'A parameter with two priors keeps the one given first, as in Ngene, and a note says so', ...
    sN.model.priors.b2 == -0.5 && nnz(contains(nt, 'has two priors')) == 1, '');

% x[x] in some alternatives only
ng3 = 'design ;alts = a, b, c ;rows = 12 ;model: U(a) = b1 * x[0,1] + b2 * s[1,2] * x / U(b) = b1 * x + b2 * s[s] * x / U(c) = b1 * x + b2 * s[s] * x $';
sN = dce_ngene(ng3);
T = add(T, 'ngene', 'x[x] in every later alternative is a scenario variable; an alternative that uses x without the copy is refused', ...
    isequal(sN.scenario, {'s'}) && throws(@() dce_ngene(strrep(ng3, 's[s] * x $', 's * x $')), 'dce:ngene:unsupported'), '');

% numbers with a decimal comma
bad = specH;
bad.model.priors.b_price = '-0,02';
bad2 = spLn;
bad2.model.random.b_c = 'normal(0,1)';
T = add(T, 'errors', 'Priors with a decimal comma are refused, not read as 10 times the number', ...
    throws(@() dce_check(bad, 'Verbose', false), 'dce:spec:priors') && throws(@() dce_check(bad2, 'Verbose', false), 'dce:spec:priors') && ...
    throws(@() dce_check(dce_ngene('design ;alts = a, b ;rows = 12 ;model: U(a) = b1[0,5] * x[0,1,2] / U(b) = b1 * x $'), 'Verbose', false), 'dce:spec:priors') && ...
    throws(@() dce_ngene('design ;alts = a, b ;rows = 12 ;eff = 0,5*m(mnl,d) ;model(m): U(a) = b1[0.5] * x[0,1,2] / U(b) = b1 * x $'), 'dce:ngene:syntax'), '');

% diagnostics of the blocks after the panel stage
Cb = dd_compile(spP);
[~, bP] = dce_block(rP.design{:, 3:end}, 2, 'Evaluate', rP.blocks, 'Verbose', false, ...
    'Info', struct('X', permute(dd_X(Cb.model(1), rP.levels), [3 1 2]), 'beta', dd_beta0(Cb.model(1))));
T = add(T, 'search', 'After the panel stage the information and D-error without a block are those of the design returned', ...
    rP.search.panelStage.accepted && max(abs(rP.blocking.leaveOneBlockOut - bP.info.LOBOratio)) < 1e-12 && ...
    max(abs(rP.blocking.informationShare - bP.info.share)) < 1e-12, sprintf('%.4f ', rP.blocking.leaveOneBlockOut));

% notes of constructed designs
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 20;
spG.attributes = struct('x1', [0 1 2], 'x2', [0 1 2], 'x3', [0 1 2], 'x4', [0 1 2]);
spG.model.utility = struct('a', 'b1*x1 + b2*x2 + b3*x3 + b4*x4', 'b', 'b1*x1 + b2*x2 + b3*x3 + b4*x4');
spG.model.priors = struct('b1', 0.3, 'b2', 0.2, 'b3', 0.4, 'b4', 0.1);
rG = dce_orthogonal(spG, 'Verbose', 0, 'Tries', 1);
T = add(T, 'designs', 'No orthogonal array found: the notes say so, and that dominated tasks break the constraints (not that they are excluded)', ...
    ~rG.search.orthogonal && any(contains(rG.notes, 'because none was found')) && ~any(contains(rG.notes, 'smallest for which one was found')) && ...
    ~rG.checks.constraintsOK && any(contains(rG.notes, 'breaks the constraints')) && ~any(contains(rG.notes, 'are excluded')), '');

% a time limit between two kicks
rG = dce_design(spX, 'Verbose', 0, 'Restarts', 1, 'Kicks', 30, 'MaxTime', 1e-3, 'Start', rXs.design);
T = add(T, 'search', 'A time limit that ends the search between two kicks is reported', rG.search.timedOut && any(contains(rG.notes, 'MaxTime')), '');

T = add(T, 'errors', 'Checkpoint in a folder that does not exist is refused before the search', ...
    throws(@() dce_design(spX, 'Verbose', 0, 'Checkpoint', fullfile(tempdir, 'dce_no_such_folder', 'ck')), 'dce:options:value'), '');

% remarks that must be true
rG = rQ;
rG.models.Sestimate = [2; 4; 20; 30; 900];
ad = struct2table(dd_advice(dd_compile(spQ), rG));
T = add(T, 'advice', 'The weakest parameter is compared with the median of the others', any(contains(ad.text, 'against a median of 12 for the other')), '');
T = add(T, 'advice', 'Blocks with fewer tasks than levels: no block can show all of them in one alternative', any(contains(a9.text, 'no block can show all of them in one alternative')), '');
spG = specH;
spG.model.priors = struct('b_price', 'N(0, 0.01)', 'b_pool', 'U(-0.2, 0.6)');
spG.dominance = false;
aG = dce_advise(spG);
T = add(T, 'advice', 'Bayesian priors that leave the sign open, also uniform ones and those centred on zero', ...
    any(contains(aG.text, 'b_price (50%), b_pool[1] (25%)')) && ~any(contains(aG.text, 'all priors are zero')), '');
T = add(T, 'advice', 'dce_advise knows the design types that set their own number of rows', ...
    height(dce_advise(rmfield(setfield(spO, 'type', 'full'), 'rows'))) == 0 && throws(@() dce_advise(setfield(spO, 'type', 'ortogonal')), 'dce:spec:type'), ''); %#ok<SFLD>

% exhaustive search: with repeated tasks, and the advice that recommends it
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 5;
spG.balance = 'none';
spG.dominance = false;
spG.unique = false;
spG.attributes = struct('x1', [0 1], 'x2', [0 1]);
spG.model.utility = struct('a', 'b1*x1 + b2*x2', 'b', 'b1*x1 + b2*x2');
spG.model.priors = struct('b1', 1.5, 'b2', -1);
rG = dce_design(spG, 'Verbose', 0, 'Method', 'exhaustive');
[~, Vg] = allTasks(dd_compile(spG));             % a.x1, a.x2, b.x1, b.x2
dX = Vg(:, 1:2) - Vg(:, 3:4);
p1 = 1 ./ (1 + exp(-dX * [1.5; -1]));
Ig = p1 .* (1 - p1) .* [dX(:, 1).^2, dX(:, 1) .* dX(:, 2), dX(:, 2).^2];
sets = nchoosek(1:20, 5) - (0:4);                % every set of 5 of the 16 tasks, with repeats
is = @(k) sum(reshape(Ig(sets, k), size(sets)), 2);
dG = max(is(1) .* is(3) - is(2).^2, 0).^(-1 / 2);
rep = any(diff(sets, 1, 2) == 0, 2);
T = add(T, 'method', 'Exhaustive search with repeated tasks allowed finds the optimum of an own enumeration, which repeats tasks', ...
    abs(rG.objective - min(dG)) < 1e-10 && min(dG(~rep)) > min(dG) * 1.01, sprintf('%.6f; without repeats %.6f', rG.objective, min(dG(~rep))));
spG = spX;
spG.rows = 5;
spG.dominance = 'auto';
spG.attributes = struct('x1', [0 1], 'x2', [0 1 2 3], 'x3', [0 1]);
spG.model.utility = struct('a', 'b1*x1 + b2*x2 + b3*x3', 'b', 'b1*x1 + b2*x2 + b3*x3');
spG.model.priors.b3 = -0.6;
aG = dce_advise(spG);
T = add(T, 'advice', 'Exhaustive search is not recommended when its list of sets, with both mirror images of a task, exceeds the limit', ...
    contains(aG.text{strcmp(aG.topic, 'size')}, 'would have to list') && throws(@() dce_design(spG, 'Verbose', 0, 'Method', 'exhaustive'), 'dce:search:exhaustive'), aG.text{strcmp(aG.topic, 'size')}(1:60));
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 40;
spG.balance = 'none';
spG.dominance = false;
names = arrayfun(@(i) sprintf('x%d', i), 1:16, 'UniformOutput', false);
spG.attributes = cell2struct(repmat({[0 1 2 3]}, 16, 1), names);
u = strjoin(strcat('b', names, '*', names), ' + ');
spG.model.utility = struct('a', u, 'b', u);
spG.model.priors.bx1 = 0.1;
aG = dce_advise(spG);
tk = str2double(regexp(aG.text{strcmp(aG.topic, 'size')}, 'about 10\^(\d+) possible designs.*about 10\^(\d+) years', 'tokens', 'once'));
want = 40 * 32 * log10(4) - gammaln(41) / log(10);          % sets of 40 out of 4^32 tasks
T = add(T, 'advice', 'Number of possible designs of a large problem', numel(tk) == 2 && abs(tk(1) - want) <= 0.5 && abs(tk(2) - tk(1) + 13) <= 3, ...
    sprintf('10^%.0f designs', want));

% a panel model with one coefficient
spG = struct();
spG.alternatives = {'a', 'b'};
spG.rows = 4;
spG.attributes.x = [0 1 2 3];
spG.dominance = false;
spG.model = struct('type', 'rppanel', 'utility', struct('a', 'b*x', 'b', 'b*x'), 'priors', struct('b', 0.4), 'random', struct('b', 'normal(0.5)'));
rG = dce_evaluate(spG, [0 1; 1 3; 2 0; 3 2], 'Verbose', 0, 'EvalPanelDraws', 4096);
rK = dce_evaluate(spG, [0 1; 1 3; 2 0; 3 2], 'Verbose', 0, 'PanelIntegration', 'prior', 'EvalRandomDraws', 2^15);
T = add(T, 'evaluation', 'A panel mixed logit with a single coefficient', abs(rG.models.Derror / rK.models.Derror - 1) < 0.02, ...
    sprintf('D-error %.4f vs %.4f by plain simulation', rG.models.Derror, rK.models.Derror));

% lowest and highest cost in every block, also of a full factorial and an orthogonal design
spG = struct();
spG.alternatives = {'a', 'b'};
spG.blocks = 5;
spG.dominance = false;
spG.attributes = struct('cost', [1 2 3 4], 'x', [0 1]);
spG.model.utility = struct('a', 'b_c*cost + b_x*x', 'b', 'b_c*cost + b_x*x');
spG.model.priors = struct('b_c', -0.3, 'b_x', 0.6);
rF = dce_full(spG, 'Rows', 15, 'Verbose', 0);
rG = dce_orthogonal(spG, 'Verbose', 0, 'MaxRows', 16);
% blocks without the lowest or the highest cost of an alternative, and the least number that the level counts allow
lack = @(r) sum(arrayfun(@(b) nnz(~ismember([1 4], r.design.a_cost(r.blocks == b))) + nnz(~ismember([1 4], r.design.b_cost(r.blocks == b))), 1:5));
least = @(r) sum(max(0, 5 - r.levelCounts([1 4], strcmp(extractAfter(r.columns, '.'), 'cost'))), 'all');
okX = @(r) isequal(r.blocking.extremeColumns, {'a.cost', 'b.cost'}) && r.blocking.extremesOK == (lack(r) == 0) && lack(r) == least(r);
T = add(T, 'designs', 'Blocks of full factorial and orthogonal designs hold the lowest and highest cost wherever possible, and say if not', ...
    okX(rF) && okX(rG), sprintf('missing %d and %d, unavoidable %d and %d', lack(rF), lack(rG), least(rF), least(rG)));

% export and command-line entry
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
T = add(T,'errors','Preflight rejects unknown design types', ...
    throws(@() dce_check(setfield(specS,'type','misspelled'),'Verbose',0),'dce:spec:type'), ''); %#ok<SFLD>
txt = evalc('f = dce_export(r1, tmp, ''Name'', ''hotel_test'');');
js = jsondecode(fileread(f.json));
Tl = readtable(f.long);
T = add(T, 'export', 'Files written and readable', all(cellfun(@isfile, struct2cell(f))) && js.rows == 18 && height(Tl) == 36, '');
lines = strtrim(splitlines(strtrim(txt)));
T = add(T, 'export', 'One line per file says where it was saved, the workbook last', ...
    numel(lines) == 6 && all(contains(lines, ' saved to: ')) && startsWith(lines{1}, 'Design saved to: ') && contains(lines{1}, f.design) && ...
    startsWith(lines{end}, 'Results saved to: ') && contains(lines{end}, f.xlsx), '');
here = pwd;
back = onCleanup(@() cd(here));
cd(tmp);
tmpFull = pwd;
txt = evalc('fr = dce_export(r1, ''relative'', ''Formats'', {''csv'', ''txt''}, ''Verbose'', false);');
[~, repFile] = dce_report(r1, 'report_only.txt');
clear back
T = add(T, 'export', 'A relative folder or file name is returned as a full path; Verbose false prints nothing', ...
    isempty(txt) && isequal(fieldnames(fr), {'design'; 'long'; 'report'}) && all(cellfun(@isfile, struct2cell(fr))) && ...
    strcmp(fr.design, fullfile(tmpFull, 'relative', 'hotel_design.csv')) && isfile(repFile) && strcmp(repFile, fullfile(tmpFull, 'report_only.txt')), '');
T = add(T, 'export', 'Existing files are not overwritten', throws(@() dce_export(r1, tmp, 'Name', 'hotel_test'), 'dce:export:exists'), '');
T = add(T, 'export', 'An unknown format is an error', throws(@() dce_export(r1, tmp, 'Name', 'nothing', 'Formats', {'pdf'}), 'dce:export:format'), '');
fclose(fopen(fullfile(tmp,'collision.xlsx'),'w'));
T = add(T,'export','A collision on the last file leaves earlier destinations untouched', ...
    throws(@() dce_export(r1,tmp,'Name','collision'),'dce:export:exists') && ~isfile(fullfile(tmp,'collision_design.csv')), '');
T = add(T,'evaluation','A blocked panel requires its actual assignment', ...
    throws(@() dce_evaluate(spP,removevars(rP.design,'Block'),'Verbose',0),'dce:design:blocks'), '');
T = add(T, 'errors', 'A design file or starting design file that does not exist', ...
    throws(@() dce_evaluate(specS, fullfile(tmp, 'no_such_design.csv'), 'Verbose', 0), 'dce:design:file') && ...
    throws(@() dce_design(specS, 'Verbose', 0, 'Start', fullfile(tmp, 'no_such_design.csv')), 'dce:design:file'), '');
spR = struct();
spR.alternatives = {'a', 'b'};
spR.rows = 4;
spR.attributes.share = [0 1/3 2/3 1];
spR.dominance = false;
spR.model.utility = struct('a', 'bs*share', 'b', 'bs*share');
spR.model.priors.bs = 0.8;
VR = [0 1/3; 1/3 1; 2/3 0; 1 2/3];
rR = dce_evaluate(spR, VR, 'Verbose', 0);
writetable(rR.design, fullfile(tmp, 'thirds.csv'));
T = add(T, 'evaluation', 'A design read from csv matches levels such as 1/3, which a text file does not hold exactly', ...
    abs(dce_evaluate(spR, fullfile(tmp, 'thirds.csv'), 'Verbose', 0).objective - rR.objective) < 1e-12 && ...
    throws(@() dce_evaluate(spR, [VR(1:3, :); 0.5 0], 'Verbose', 0), 'dce:design:levels'), '');
spR.attributes = struct('X', [0 1 2], 'x', [0 1 2]);
spR.model.utility = struct('a', 'b1*X + b2*x', 'b', 'b1*X + b2*x');
spR.model.priors = struct('b1', 0.5, 'b2', -0.3);
rR = dce_evaluate(spR, [0 1 2 1; 1 2 0 0; 2 0 1 2; 0 0 1 1], 'Verbose', 0);
T = add(T, 'evaluation', 'Columns of a design table whose names differ only in upper and lower case are kept apart, also when one is missing', ...
    abs(dce_evaluate(spR, rR.design, 'Verbose', 0).objective - rR.objective) < 1e-12 && ...
    throws(@() dce_evaluate(spR, removevars(rR.design, 'a_X'), 'Verbose', 0), 'dce:design:columns'), '');
spR.attributes = struct('Block', [0 1 2], 'x', [0 1 2]);
spR.model.utility = struct('a', 'b1*Block + b2*x', 'b', 'b1*Block + b2*x');
rR = dce_evaluate(spR, [0 1 2 1; 1 2 0 0; 2 0 1 2; 0 0 1 1], 'Verbose', 0);
fr = dce_export(rR, tmp, 'Name', 'block_attribute', 'Verbose', false);
T = add(T, 'export', 'An attribute called Block does not collide with the block column of the long file', ...
    isequal(readtable(fr.long).Properties.VariableNames, {'Task', 'Block', 'Alternative', 'Block_1', 'x'}), '');
for constructed = {rFr2, rOb, rOs}
    x = constructed{1};
    files = dce_export(x,tmp,'Name',x.spec.type,'Verbose',false);
    exported = jsondecode(fileread(files.json));
    reproduced = dce_design(exported.spec,'Seed',exported.seed,'Verbose',0);
    T = add(T,'export',['Construction survives export and replay: ' x.spec.type], ...
        all(cellfun(@isfile,struct2cell(files))) && isequal(reproduced.design,x.design), '');
end
sj = fullfile(tmp, 'spec.json');
fid = fopen(sj, 'w');
fprintf(fid, '%s', jsonencode(specS));
fclose(fid);
txt = evalc('sm = dce_cli(sj, fullfile(tmp, ''cli''), ''Restarts'', 3, ''Kicks'', 1);');
T = add(T, 'export', 'JSON specification through dce_cli gives the same design', ...
    sm.ok && contains(txt, 'DCE_RESULT {') && abs(sm.objective - r1.objective) < 1e-12 && isfile(sm.files.xlsx), '');
bad = specS;
bad.reject = {'hotel1.price > 0'};          % the search would stop with dce:search:infeasible
sb = fullfile(tmp, 'infeasible.json');
fid = fopen(sb, 'w');
fprintf(fid, '%s', jsonencode(bad));
fclose(fid);
txt = evalc('early = throws(@() dce_cli(sb, fullfile(tmp, ''cli'')), ''dce:export:exists'');');
T = add(T, 'export', 'dce_cli reports existing output files before the search', early && contains(txt, 'DCE_RESULT {"ok":false'), '');
bad = specS;
bad.name = char([104 111 116 101 108 32 380 243 322 119]);     % a name with Polish letters
txt = evalc('sn = dce_cli(bad, fullfile(tmp, ''cli-ascii''), ''Evaluate'', sm.files.design);');
lines = splitlines(strtrim(txt));
last = char(lines(end));
T = add(T, 'export', 'DCE_RESULT is plain ASCII, with other characters escaped', ...
    startsWith(last, 'DCE_RESULT ') && all(double(last) < 127) && strcmp(jsondecode(extractAfter(last, 'DCE_RESULT ')).name, bad.name) && strcmp(sn.name, bad.name), '');
txt = evalc('dce_cli(sj, fullfile(tmp, ''cli-eval''), ''Evaluate'', sm.files.design)');
lines = splitlines(strtrim(txt));
last = char(lines(end));
T = add(T, 'export', 'Unassigned CLI call ends with machine-readable JSON', ...
    startsWith(last, 'DCE_RESULT ') && jsondecode(extractAfter(last, 'DCE_RESULT ')).ok, '');
txt = evalc('dce_cli(sj, fullfile(tmp, ''cli-verbose''), ''Evaluate'', sm.files.design, ''Verbose'', 1)');
lines = splitlines(strtrim(txt));
T = add(T, 'export', 'dce_cli passes Verbose on: the report is printed and DCE_RESULT stays the last line', ...
    contains(txt, 'Design "hotel"') && startsWith(char(lines(end)), 'DCE_RESULT '), '');
fg = dce_export(rQ, tmp, 'Name', 'guard', 'Formats', {'txt'}, 'Verbose', false);
txt = evalc('okE = throws(@() dce_cli(specS, fullfile(tmp, ''guard''), ''Evaluate'', ''''), ''dce:options:value'') && throws(@() dce_cli(specS, fullfile(tmp, ''guard''), ''Overwrite'', ''false''), ''dce:options:value'');');
T = add(T, 'errors', 'An empty Evaluate and an Overwrite given as text are errors; no design is searched for and no file replaced', ...
    okE && throws(@() dce_export(rQ, tmp, 'Name', 'guard', 'Formats', {'txt'}, 'Overwrite', 'false'), 'dce:options:value') && ...
    isfile(fg.report) && ~isfolder(fullfile(tmp, 'guard')), '');
spI = struct();
spI.alternatives = {'a', 'b'};
spI.rows = 4;
spI.attributes.x = [0 1 2];
spI.dominance = false;
spI.model.utility = struct('a', 'asc + b*x', 'b', 'asc + b*x');      % the same constant in both: not identified
spI.model.priors = struct('asc', 0.1, 'b', 0.5);
fi = dce_export(dce_evaluate(spI, [0 1; 1 2; 2 0; 0 2], 'Verbose', 0), tmp, 'Name', 'infinite', 'Formats', {'xlsx'}, 'Verbose', false);
Mi = readcell(fi.xlsx, 'Sheet', 'Models');
T = add(T, 'export', 'An infinite D-error is an empty cell in the workbook, not 65535, and the Notes sheet says why', ...
    all(cellfun(@(v) isa(v, 'missing'), Mi(2:end, strcmp(Mi(1, :), 'Derror')))) && ...
    any(contains(string(readcell(fi.xlsx, 'Sheet', 'Notes')), 'is not identified at the prior means')), '');
% ================ 7. guard rails, check mode, sample size, simulation, schedule ================
% (version 0.5.0)
g = struct();
g.alternatives = {'a', 'b', 'sq'};
g.rows = 24;
g.blocks = 3;
g.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
g.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
g.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
ug = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
g.model.utility = struct('a', ug, 'b', ug, 'sq', 'asc_sq');
g.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
cg = dce_check(g);
rd = cg.models{1}.reading;
T = add(T, 'guard', 'dce_check reads every coefficient in words: level, base level, prior, effect over the range', ...
    numel(rd) == 5 && contains(rd{2}, 'quality = 2 compared with quality = 0 (the base level)') && contains(rd{4}, 'utility changes by -1.2') && ...
    contains(rd{5}, 'constant of sq'), rd{2});
T = add(T, 'guard', 'A sound specification gets no warning on its priors', ~any(strcmp({cg.advice.level}, 'warning')), '');
gw = g;
gw.model.priors.b_cost = 0.3;                    % per 10 instead of per 1, and the wrong sign
aw = dce_check(gw);
wt = {aw.advice(strcmp({aw.advice.level}, 'warning')).text};
T = add(T, 'guard', 'A prior that moves utility by more than 6 over the range of its attribute is a warning (units)', ...
    any(contains(wt, 'b_cost (prior 0.3 x range 0 to 40 = 12.0)')), '');
T = add(T, 'guard', 'A positive prior for a cost coefficient is a warning (sign)', any(contains(wt, 'a higher cost would make an alternative more attractive')), '');
gl = g;
gl.model.type = 'rppanel';
gl.model.priors.b_cost = log(0.03);
gl.model.random = struct('b_cost', '-lognormal(0.5)');
cl = dce_check(gl);
T = add(T, 'guard', 'The reading of a lognormal coefficient gives its median', contains(cl.models{1}.reading{4}, 'median coefficient of -0.03'), cl.models{1}.reading{4});
% a constant next to dummies whose base level only the status quo has
gn = g;
gn.altLevels.a.quality = [1 2];
gn.altLevels.b.quality = [1 2];
an = dce_check(gn);
tn = {an.advice(strcmp({an.advice.level}, 'warning')).text};
msgN = '';
try
    dce_design(gn, 'Verbose', 0);
catch errN
    msgN = [errN.identifier ' ' errN.message];
end
T = add(T, 'guard', 'Coefficients that no design can tell apart are named before the search (constant next to dummies whose base only the status quo has)', ...
    startsWith(msgN, 'dce:search:notIdentified') && contains(msgN, 'b_q[1] + b_q[2] + asc_sq') && any(contains(tn, 'b_q[1] + b_q[2] + asc_sq')), '');
gs = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'scenario', {{'season'}});
gs.attributes = struct('x', [0 1 2], 'p', [1 2 3], 'season', [0 1]);
gs.model.utility = struct('a', 'b_x*x + b_p*p + b_s*season', 'b', 'b_x*x + b_p*p + b_s*season');
gs.model.priors = struct('b_x', 0.4, 'b_p', -0.3, 'b_s', 0.2);
as = dce_check(gs);
T = add(T, 'guard', 'The main effect of a scenario variable is reported as not identified by any design', ...
    any(contains({as.advice.text}, 'b_s has no variation between the alternatives')), '');
gk = gs;
gk.exclude = {'b_s'};
gk.excludeMode = 'known';
[~, stop] = dd_identify(dd_compile(gk));
T = add(T, 'guard', 'A known scenario term cannot stop the search', isempty(stop), '');
[~, stop] = dd_identify(dd_compile(gn), ones(8, numel(dd_compile(gn).L)));
T = add(T, 'guard', 'A subset is never an impossibility certificate', isempty(stop), '');
gBad = g; gBad.attributes.quality = [0 1 49]; gBad.base.quality = '1';
T = add(T, 'guard', 'Text base is not converted into character codes', throws(@() dce_check(gBad), 'dce:spec:base'), '');
gFull = g; gFull.type = 'full'; gFull = rmfield(gFull, 'rows');
cgFull = dce_check(gFull);
T = add(T, 'guard', 'Construction keeps requested block count and no invented row count', ...
    isnan(cgFull.rows) && cgFull.blocks == 3 && strcmp(cgFull.specHash, dd_spechash(gFull)), '');
% check mode of dce_cli
fg = fullfile(tmp, 'guard.json');
fid = fopen(fg, 'w'); fprintf(fid, '%s', jsonencode(gw)); fclose(fid);
before = numel(dir(tmp));
txt = evalc('sc = dce_cli(fg, '''', ''Check'', true);');
lines = splitlines(strtrim(txt));
jc = jsondecode(extractAfter(char(lines(end)), 'DCE_RESULT '));
T = add(T, 'guard', 'dce_cli with Check: the reading and the warnings as JSON, no search and no files', ...
    jc.ok && strcmp(jc.mode, 'check') && numel(jc.models.reading) == 5 && numel(jc.warnings) >= 2 && numel(dir(tmp)) == before && isfield(sc, 'columns'), '');
T = add(T, 'guard', 'Check excludes simulation options', ...
    throws(@() dce_cli(fg, '', 'Check', true, 'Simulate', true), 'dce:options:value'), '');
% respondents needed
rg = dce_design(g, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
sg = rg.models.Sestimate;
T = add(T, 'guard', 'result.sampleSize: replications of the design times the number of blocks, with the weakest parameter', ...
    rg.sampleSize.respondents == ceil(max(sg) * 3 - 1e-9) && rg.sampleSize.tasksPerRespondent == 8 && ...
    strcmp(rg.sampleSize.weakest, rg.models.parameters{find(sg == max(sg), 1)}) && contains(dce_report(rg), sprintf('on criterion parameters with a non-zero prior: %d,', rg.sampleSize.respondents)), ...
    sprintf('%d respondents', rg.sampleSize.respondents));
% simulation of the survey
sm1 = dce_simulate(rg, 'Respondents', 600, 'Replications', 200, 'Cost', 'b_cost', 'Verbose', 0);
ratio = sm1.parameters.EmpiricalSD ./ sm1.parameters.PredictedSE;
zb = abs(sm1.parameters.MeanEstimate - sm1.parameters.Truth) ./ (sm1.parameters.EmpiricalSD / sqrt(200));
T = add(T, 'simulate', 'dce_simulate: the estimates centre on the priors and spread as the design predicts', ...
    sm1.converged == 1 && all(ratio > 0.8 & ratio < 1.25) && all(zb < 4) && all(abs(sm1.parameters.Coverage - 0.95) < 0.06), ...
    sprintf('SD ratios %.2f-%.2f', min(ratio), max(ratio)));
T = add(T, 'simulate', 'dce_simulate: power of a strong coefficient is 1, WTP medians are near the true ratios', ...
    sm1.parameters.Power(4) > 0.99 && all(abs(sm1.wtp.Median ./ sm1.wtp.Truth - 1) < 0.1) && sm1.costNotNegative == 0 && height(sm1.wtp) == 3, '');
gt = g;
gt.model.priors.b_acc = 0.6;
sm2 = dce_simulate(rg, 'Respondents', 600, 'Replications', 60, 'Truth', gt, 'Data', true, 'Verbose', 0);
ch = sm2.data;
T = add(T, 'simulate', 'dce_simulate with Truth: the choices follow the other values; Data holds one choice per respondent and task', ...
    abs(sm2.parameters.Truth(3) - 0.6) < 1e-12 && abs(sm2.parameters.MeanEstimate(3) - 0.6) < 0.05 && height(ch) == 600 * 8 * 3 && ...
    sum(ch.Chosen) == 600 * 8 && all(accumarray([ch.Respondent ch.Task], ch.Chosen, [], @sum, 1) == 1, 'all'), '');
T = add(T, 'simulate', 'dce_simulate: an unknown cost coefficient and a Truth with other coefficients are errors', ...
    throws(@() dce_simulate(rg, 'Cost', 'b_price', 'Verbose', 0), 'dce:simulate:cost') && throws(@() dce_simulate(rg, 'Truth', gs, 'Verbose', 0), 'dce:simulate:truth'), '');
fid = fopen(fullfile(tmp, 'guard2.json'), 'w'); fprintf(fid, '%s', jsonencode(g)); fclose(fid);
txt = evalc('ss = dce_cli(fullfile(tmp, ''guard2.json''), fullfile(tmp, ''sim''), ''Simulate'', true, ''Replications'', 40, ''Cost'', ''b_cost'', ''Restarts'', 1, ''Kicks'', 0);');
T = add(T, 'simulate', 'dce_cli with Simulate: power and WTP in DCE_RESULT', contains(txt, '"simulation":{') && numel(ss.simulation.parameters) == 5 && numel(ss.simulation.wtp) == 3, '');
gTruth = g;
gTruth.model.utility.a = [ug ' + b_acc*quality'];
T = add(T, 'simulate', 'Reject a different regressor under the same name', ...
    throws(@() dce_simulate(rg, 'Truth', gTruth, 'Verbose', 0), 'dce:simulate:truth'), '');
sep = struct('alternatives', {{'a','b'}}, 'rows', 2, 'dominance', false, 'balance', 'none');
sep.attributes.x = [0 1 2];
sep.model.utility = struct('a','bx*x','b','bx*x');
% One respondent, both differences equal to one. Force two successes
% with a large positive generating coefficient.
sep.model.priors.bx = 20;
sSep = dce_simulate(sep, [1 0; 2 1], 'Replications', 2, 'Respondents', 1, 'Seed', 1, 'Verbose', 0);
T = add(T, 'simulate', 'Separated samples have no finite MLE', sSep.converged == 0 && isnan(sSep.parameters.Power), '');
% the schedule of the search
ra = dce_design(g, 'Verbose', 0, 'Restarts', 6, 'Kicks', 60, 'Schedule', 'adaptive');
rb = dce_design(g, 'Verbose', 0, 'Restarts', 6, 'Kicks', 60, 'Schedule', 'adaptive');
r0 = dce_design(g, 'Verbose', 0, 'Restarts', 6, 'Kicks', 0);
rh = dce_design(g, 'Verbose', 0, 'Restarts', 6, 'Kicks', 60);
T = add(T, 'search', 'Schedule ''adaptive'': reproducible, never worse than without rounds, and it says whether two chains agreed', ...
    isequal(ra.design, rb.design) && ra.objective <= r0.objective * (1 + 1e-12) && strcmp(ra.search.schedule.schedule, 'adaptive') && ...
    islogical(ra.search.schedule.agreed) && ra.search.schedule.kickRounds > 0, sprintf('agreed %d after %d rounds', ra.search.schedule.agreed, ra.search.schedule.kickRounds));
T = add(T, 'search', 'Schedule ''halving'' is the default and is recorded', strcmp(rh.search.schedule.schedule, 'halving') && rh.objective <= r0.objective * (1 + 1e-12), '');
rtiny = dce_design(g, 'Verbose', 0, 'Restarts', 4, 'Kicks', 1, 'Extend', 0, 'Schedule', 'adaptive');
T = add(T, 'search', 'Adaptive respects small budgets', rtiny.search.schedule.kickRounds <= 2, '');
% simulation error of panel D-errors
pb = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'blocks', 3, 'dominance', false);
pb.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
pb.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), 'priors', struct('bx', 0.5, 'bp', -0.4), 'random', struct('bx', 'normal(0.4)'));
rp = dce_design(pb, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0);
Tp = rp.design;
rl = dce_evaluate(pb, Tp, 'EvalPanelDraws', 8192, 'Verbose', 0);
T = add(T, 'panel', 'Filling never reduces requested precision', ...
    all(rl.models.panelIntegration.drawsPerSetByBlock == 4096), '');
pbAll = pb; pbAll.panelUnit = 'design';
rAll = dce_evaluate(pbAll, Tp, 'Verbose', 0);
sAll = dce_simulate(rAll, 'Respondents', 20, 'Replications', 3, 'Data', true, 'Verbose', 0);
T = add(T, 'simulate', 'Whole-panel respondent answers all tasks and original block labels remain', ...
    height(sAll.data) == 20 * 12 * 2 && numel(unique(sAll.data.Block)) == 3 && ...
    all(accumarray(sAll.data.Respondent, sAll.data.Chosen) == 12) && all(isnan(sAll.parameters.Coverage)), '');
dv = arrayfun(@(k) getfield(getfield(dce_evaluate(pb, Tp(circshift(1:12, k), :), 'Verbose', 0), 'models'), 'Derror'), [0 5 7]); %#ok<GFLD>
T = add(T, 'panel', 'Few choice sequences: relative range over three row orders below 0.4%', ...
    (max(dv) - min(dv)) / mean(dv) < 0.004 && rp.models.panelIntegration.se < 0.004, sprintf('range %.3f%%, se %.3f%%', 100 * (max(dv) - min(dv)) / mean(dv), 100 * rp.models.panelIntegration.se));
if ~quick
    pw = g;
    pw.rows = 24; pw.blocks = 2;
    pw.model.type = 'rppanel';
    pw.model.utility = struct('a', 'b_q*quality + b_acc*access + b_cost*cost', 'b', 'b_q*quality + b_acc*access + b_cost*cost', 'sq', 'asc_sq');
    pw.model.priors = struct('b_q', 0.6, 'b_acc', 0.5, 'b_cost', -0.04, 'asc_sq', 0.3);
    pw.model.random = struct('b_q', 'normal(0.8)', 'b_acc', 'normal(1.0)');
    rw = dce_design(pw, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'EvalPanelRespondents', 1000);
    dw = arrayfun(@(sd) getfield(getfield(dce_evaluate(pw, rw.design, 'Verbose', 0, 'Seed', sd, 'EvalPanelRespondents', 1000), 'models'), 'Derror'), 11:14); %#ok<GFLD>
    sew = rw.models.panelIntegration.se;
    % (the figure now comes from repetitions of the evaluation, see section 9, where the advice is checked as well)
    T = add(T, 'panel', 'Simulated respondents: the noise figure has the scale of the spread over other seeds', ...
        isfinite(sew) && sew > std(dw) / mean(dw) / 4 && sew < 4 * std(dw) / mean(dw) && sew < 0.1, ...
        sprintf('se %.2f%%, spread over 4 seeds %.2f%%', 100 * sew, 100 * std(dw) / mean(dw)));
end
% errors found in the review of version 0.4.0
ol = struct('alternatives', {{'sq', 'a', 'b'}}, 'rows', 8, 'dominance', false);
ol.attributes = struct('q', [0 1 2], 'cost', 10);
ol.altLevels = struct('a', struct('cost', [20 40 80]), 'b', struct('cost', [20 40 80]));
ol.fixed.sq = struct('q', 0, 'cost', 0);
ol.model.utility = struct('sq', 'b_q.dummy*q + b_c*cost', 'a', 'b_q.dummy*q + b_c*cost', 'b', 'b_q.dummy*q + b_c*cost');
ol.model.priors = struct('b_q', [0.3 0.7], 'b_c', -0.02);
co = dce_check(ol);
T = add(T, 'levels', 'altLevels of an attribute that has one level in spec.attributes are used (they were ignored)', ...
    isequal(co.columns.Column', {'a.q', 'a.cost', 'b.q', 'b.cost'}), strjoin(co.columns.Column', ', '));
bad = {'altLevels', struct('a', [20 40]), 'dce:spec:altLevels'; 'fixed', struct('sq', 0), 'dce:spec:fixed'; 'base', 0, 'dce:spec:base'; ...
    'labels', {{'a', 'b'}}, 'dce:spec:labels'; 'notes', 5, 'dce:spec:type'; 'balance', true, 'dce:spec:balance'; 'unique', 'false', 'dce:spec:unique'; ...
    'mirror', 'no', 'dce:spec:mirror'; 'blocks', '3', 'dce:spec:blocks'; 'rows', '24', 'dce:spec:rows'; 'weights', '1', 'dce:spec:weights'; ...
    'dominance', [1 2], 'dce:spec:dominance'; 'frequency', struct('access', struct('exact', '12')), 'dce:spec:frequency'};
okT = true;
for i = 1:size(bad, 1)
    gb = g;
    gb.(bad{i, 1}) = bad{i, 2};
    okT = okT && throws(@() dce_check(gb), bad{i, 3});
end
T = add(T, 'errors', 'Values of the wrong type in a specification are errors that name the field, not MATLAB errors', okT, '');
ge = g;
ge.attributes = jsondecode('{"quality":[0,1,2],"access":[0,1],"cost":[0,10,20,30,40],"end":[1,2]}');
ge.model.utility.a = [ug ' + b_e*end'];
ge.model.utility.b = [ug ' + b_e*end'];
T = add(T, 'errors', 'An attribute may have the name of a MATLAB keyword', numel(dce_check(ge).models{1}.reading) == 6, '');
% dominance against the status quo
gd = g;
gd.dominance = {'a', 'b', 'sq'};
rdm = dce_design(gd, 'Verbose', 0, 'Restarts', 2, 'Kicks', 6);
Dd = rdm.design;
worse = (Dd.a_quality == 0 & Dd.a_access == 0) | (Dd.b_quality == 0 & Dd.b_access == 0);
Vd = [0 0 20 1 1 30; 1 0 10 0 1 20; 2 1 30 1 0 10; 0 1 10 1 0 20; 2 0 40 0 1 10; 1 1 30 2 0 20; 0 0 10 2 1 40; 2 1 40 1 0 30; 1 0 20 0 1 10; 0 1 30 2 0 40; 2 0 20 1 1 30; 1 1 40 0 0 30];
ev = dce_evaluate(g, Vd, 'Verbose', 0);
T = add(T, 'dominance', 'A status quo in the dominance list: no programme that is no better on any attribute; without it the advice counts such tasks', ...
    ~any(worse) && rdm.checks.constraintsOK && any(contains({ev.advice.text}, 'In 3 of the 12 tasks a designed alternative and sq are identical or one of them is at least as good')), '');
% the status quo is compared at the levels that the card shows, also where its utility is a constant only
gq = gd;
gq.fixed.sq.quality = 1;
gq.balance = 'none';               % a programme without access needs the best quality here, so the levels cannot be balanced
rq = dce_design(gq, 'Verbose', 0, 'Restarts', 2, 'Kicks', 6);
Dq = rq.design;
noBetter = (Dq.a_quality <= 1 & Dq.a_access == 0) | (Dq.b_quality <= 1 & Dq.b_access == 0);
go = g;
go.alternatives = {'a', 'b', 'none'};
go.fixed = struct();
go.altLevels = struct();
go.attributes.cost = [10 20 30 40];
go.model.utility = struct('a', ug, 'b', ug, 'none', 'asc_none');
go.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_none', 0.2);
ro = dce_design(go, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0);
T = add(T, 'dominance', 'A status quo with a constant only is compared at its fixed levels; an opt-out without levels gets no remark', ...
    ~any(noBetter) && any(contains(rq.notes, 'its fixed level is valued with the coefficients of the other')) && ...
    ~any(contains({ro.advice.text}, 'is at least as good as')), '');
% ======================= 8. criteria for willingness to pay and sample size ======================
% (C-error and S-error: checks of this feature go between this line and the next section)
% The specification g of section 7: coefficients b_q[1], b_q[2], b_acc, b_cost, asc_sq; b_cost is found by its name.
Cc8 = dd_compile(g);
Mc8 = Cc8.model(1);
dc8 = dd_draws(Cc8, 1, 1, 1, 'sobol', 0);
rsC8 = RandStream('mrg32k3a', 'Seed', 8);
Da8 = dd_initial(Cc8, rsC8);
Db8 = dd_initial(Cc8, rsC8);
Ia8 = sum(dd_rowinfo(Mc8, dd_X(Mc8, Da8), dc8), 3);
Ib8 = sum(dd_rowinfo(Mc8, dd_X(Mc8, Db8), dc8), 3);
Va8 = cell2mat(arrayfun(@(k) Cc8.LV{k}(Da8(:, k)), 1:Cc8.K, 'UniformOutput', false));
% the C-error against the delta method with numerical derivatives of the ratios
numJ8 = @(f, x) cell2mat(arrayfun(@(i) (f(x + 1e-6 * ((1:numel(x))' == i)) - f(x - 1e-6 * ((1:numel(x))' == i))) / 2e-6, 1:numel(x), 'UniformOutput', false));
Jw8 = numJ8(@(b) -b(1:3) / b(4), Mc8.b0);
vw8 = diag(Jw8 / Ia8 * Jw8');
ea8 = dce_evaluate(g, Va8, 'Verbose', 0);
dcC8 = dd_draws(dd_compile(setfield(g, 'criterion', 'c')), 1, 1, 1, 'sobol', 0);       %#ok<SFLD> (with the terms of the criterion stored in the draws)
T = add(T, 'criteria', 'C-error = sum of the variances of -b / b_cost by the delta method (numerical derivatives of the ratios)', ...
    Mc8.wtp.cost == 4 && isequal(Mc8.wtp.num, [1 2 3]) && abs(dd_crit(Ia8, Mc8, 'c', dc8) / sum(vw8) - 1) < 1e-8 && dd_crit(Ia8, Mc8, 'c', dcC8) == dd_crit(Ia8, Mc8, 'c', dc8) && ...
    abs(ea8.models.Cerror / sum(vw8) - 1) < 1e-8 && max(abs(ea8.models.wtp.SE ./ sqrt(vw8) - 1)) < 1e-8 && ...
    max(abs(ea8.models.wtp.Value - [0.35; 0.6; 0.3] / 0.03)) < 1e-12, sprintf('%.6g vs %.6g', ea8.models.Cerror, sum(vw8)));
% the S-error is the largest S-estimate
sa8 = ea8.models.Sestimate;
T = add(T, 'criteria', 'S-error = the largest S-estimate of the criterion parameters with a non-zero prior, with the name of that parameter', ...
    abs(dd_crit(Ia8, Mc8, 's', dc8) / max(sa8) - 1) < 1e-10 && abs(ea8.models.Serror / max(sa8) - 1) < 1e-10 && ...
    strcmp(ea8.models.Sweakest, ea8.models.parameters{sa8 == max(sa8)}) && abs(ea8.sampleSize.replications / ea8.models.Serror - 1) < 1e-10, ...
    sprintf('%.4f, %s', ea8.models.Serror, ea8.models.Sweakest));
gz8 = g;
gz8.model.priors.b_acc = 0;
gz8.exclude = {'asc_sq'};
ez8 = dce_evaluate(gz8, Va8, 'Verbose', 0);
sz8 = ez8.models.Sestimate;
T = add(T, 'criteria', 'S-error leaves out a zero prior and a parameter outside the criterion', ...
    isnan(sz8(3)) && abs(ez8.models.Serror / max(sz8(1:4)) - 1) < 1e-10 && sz8(5) > ez8.models.Serror, sprintf('%.2f, asc_sq %.2f', ez8.models.Serror, sz8(5)));
% gradient and lower bound, as for the D-error and A-error
w8 = zeros(1, 0);
for cr8 = 'cs'
    Gt8 = dd_critgrad(Ia8, Mc8, cr8, dc8);
    slope8 = sum(Gt8 .* (Ib8 - Ia8), 'all');
    num8 = (dd_crit(Ia8 + 1e-6 * (Ib8 - Ia8), Mc8, cr8, dc8) - dd_crit(Ia8 - 1e-6 * (Ib8 - Ia8), Mc8, cr8, dc8)) / 2e-6;
    w8 = [w8, abs(num8 / slope8 - 1), dd_crit(Ib8, Mc8, cr8, dc8) - dd_crit(Ia8, Mc8, cr8, dc8) - slope8]; %#ok<AGROW>
end
T = add(T, 'criteria', 'Gradient of the C-error and S-error: equals the numerical derivative and bounds the criterion from below', ...
    all(w8([1 3]) < 1e-5) && all(w8([2 4]) >= 0), sprintf('%.1e ', w8));
% the same with parameters that are known or nuisance, weights, and Bayesian priors (mean and the stand-in for the median)
w8 = zeros(1, 0);
gv8 = g;
gv8.wtp = struct('cost', 'b_cost', 'parameters', {{'b_q', 'b_acc'}}, 'weights', [1 4]);
gv8.model.priors.b_cost = 'N(-0.03, 0.004)';
gv8.model.priors.b_acc = 'U(0.1, 0.5)';
gv8.exclude = {'asc_sq'};
for ex8 = {'nuisance', 'known'}
    for st8 = {'mean', 'midmean'}
        gv8.excludeMode = ex8{1};
        Cv8 = dd_compile(gv8);
        Cv8.model(1).stat = st8{1};
        Mv8 = Cv8.model(1);
        dv8 = dd_draws(Cv8, 33, 1, 1, 'sobol', 0);
        Iva8 = sum(dd_rowinfo(Mv8, dd_X(Mv8, Da8), dv8), 3);
        Ivb8 = sum(dd_rowinfo(Mv8, dd_X(Mv8, Db8), dv8), 3);
        for cr8 = 'cs'
            Gt8 = dd_critgrad(Iva8, Mv8, cr8, dv8);
            slope8 = sum(Gt8 .* reshape(Ivb8 - Iva8, size(Gt8)), 'all');
            num8 = (dd_crit(Iva8 + 1e-6 * (Ivb8 - Iva8), Mv8, cr8, dv8) - dd_crit(Iva8 - 1e-6 * (Ivb8 - Iva8), Mv8, cr8, dv8)) / 2e-6;
            gap8 = dd_crit(Ivb8, Mv8, cr8, dv8) - dd_crit(Iva8, Mv8, cr8, dv8) - slope8;
            w8 = [w8; abs(num8 / slope8 - 1), gap8 * strcmp(st8{1}, 'mean')]; %#ok<AGROW>
        end
    end
end
[~, frv8] = dd_crit(Iva8, Mv8, 'c', dv8);
bv8 = dv8.B;
c18 = 0;
for k = 1:3
    jk8 = zeros(4, 1);
    jk8(k) = -1 / bv8(4, 1);
    jk8(4) = bv8(k, 1) / bv8(4, 1)^2;
    c18 = c18 + (1 + 3 * (k == 3)) * (jk8' / Iva8(1:4, 1:4, 1, 1) * jk8);
end
T = add(T, 'criteria', 'The same for Bayesian priors (mean: a bound; stand-in for the median: the derivative), known and nuisance parameters, weights', ...
    all(w8(:, 1) < 1e-4) && all(w8(:, 2) >= 0) && abs(frv8(1) / c18 - 1) < 1e-10, sprintf('%.1e, draw 1: %.6g vs %.6g', max(w8(:, 1)), frv8(1), c18));
% a search on the criterion beats the D-optimal design on it (same specification, seed and effort), at a cost in D-error
gC8 = g;
gC8.criterion = 'c';
gS8 = g;
gS8.criterion = 's';
rC8 = dce_design(gC8, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
rS8 = dce_design(gS8, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
T = add(T, 'criteria', 'Criterion ''c'': lower C-error than the D-optimal design, which keeps the lower D-error', ...
    rC8.models.Cerror < rg.models.Cerror * 0.99 && rC8.models.Derror > rg.models.Derror && strcmp(rC8.criterion, 'c') && ...
    rC8.objective == rC8.models.Cerror && rC8.checks.constraintsOK && rC8.checks.frequenciesOK, ...
    sprintf('C-error %.5g vs %.5g, D-error %.5f vs %.5f', rC8.models.Cerror, rg.models.Cerror, rC8.models.Derror, rg.models.Derror));
T = add(T, 'criteria', 'Criterion ''s'': lower S-error than the D-optimal design, which keeps the lower D-error', ...
    rS8.models.Serror < rg.models.Serror * 0.99 && rS8.models.Derror > rg.models.Derror && strcmp(rS8.criterion, 's') && ...
    rS8.objective == rS8.models.Serror && rS8.sampleSize.respondents < rg.sampleSize.respondents, ...
    sprintf('S-error %.4g vs %.4g, D-error %.5f vs %.5f', rS8.models.Serror, rg.models.Serror, rS8.models.Derror, rg.models.Derror));
eC8 = dce_evaluate(gC8, rC8.design, 'Verbose', 0);
T = add(T, 'criteria', 'Evaluating the generated design returns the same C-error; the default criterion still gives the design of section 7', ...
    abs(eC8.models.Cerror / rC8.models.Cerror - 1) < 1e-12 && strcmp(rg.criterion, 'd') && strcmp(rg.models.criterionName, 'd') && rg.models.criterion == rg.models.Derror, '');
% a small problem: the search finds the optimum that the exhaustive method lists (58905 designs)
gx8 = struct('alternatives', {{'a', 'b'}}, 'rows', 4, 'dominance', false);
gx8.attributes = struct('x', [0 1], 'cost', [1 2 3]);
gx8.model.utility = struct('a', 'b_x*x + b_cost*cost', 'b', 'b_x*x + b_cost*cost');
gx8.model.priors = struct('b_x', 0.5, 'b_cost', -0.4);
okX8 = true;
dX8 = '';
for cr8 = 'cs'
    gx8.criterion = cr8;
    rx8 = dce_design(gx8, 'Verbose', 0, 'Method', 'exhaustive');
    rh8 = dce_design(gx8, 'Verbose', 0, 'Restarts', 8, 'Kicks', 24);
    okX8 = okX8 && abs(rh8.objective / rx8.objective - 1) < 1e-9 && rx8.objective == rx8.models.criterion && rx8.search.exhaustive.designs > 1000;
    dX8 = sprintf('%s%s: %.6g vs %.6g; ', dX8, cr8, rh8.objective, rx8.objective);
end
T = add(T, 'criteria', 'Small problem: the search on the C-error and on the S-error finds the optimum of the exhaustive method', okX8, dX8);
% level frequencies with room: whole tasks are replaced too (row exchange)
gf8 = gC8;
gf8.frequency.cost = struct('min', 3, 'max', 9);
rf8 = dce_design(gf8, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
cf8 = rf8.levelCounts(1:4, [3 6]);
T = add(T, 'criteria', 'Criterion ''c'' with frequency bounds: row exchange is used, the bounds hold, and the C-error is not above that with exact balance', ...
    strcmp(rf8.search.method, 'both') && rf8.search.rowMoves > 0 && all(cf8(:) >= 3 & cf8(:) <= 9) && rf8.models.Cerror <= rC8.models.Cerror * 1.001, ...
    sprintf('%.5g vs %.5g, counts %s', rf8.models.Cerror, rC8.models.Cerror, mat2str(cf8')));
% a weighted sum of two criteria: the same model listed twice
gW8 = rmfield(g, 'model');
mD8 = g.model;
mD8.name = 'D';
mW8 = g.model;
mW8.name = 'WTP';
mW8.criterion = 'c';
gW8.models = {mD8, mW8};
gW8.weights = [1 1];
rW8 = dce_design(gW8, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
sc8 = rW8.search.evaluationReference;
score8 = @(r) r.models(1).Derror / sc8(1) + r.models(1).Cerror / sc8(2);
T = add(T, 'criteria', 'Two entries of one model with criteria ''d'' and ''c'': the weighted sum of both on their own scales, a compromise between the two designs', ...
    strcmp(rW8.criterion, 'd+c') && isequal({rW8.models.criterionName}, {'d', 'c'}) && rW8.search.normalized && ...
    abs(rW8.search.evaluatedScore - (rW8.models(1).Derror / sc8(1) + rW8.models(2).Cerror / sc8(2))) < 1e-10 && rW8.models(2).criterion == rW8.models(2).Cerror && ...
    score8(rW8) <= min(score8(rg), score8(rC8)) * 1.001 && rW8.models(1).Cerror < rg.models.Cerror && rW8.models(1).Derror < rC8.models.Derror, ...
    sprintf('score %.4f (D-optimal %.4f, C-optimal %.4f)', score8(rW8), score8(rg), score8(rC8)));
% the result, the report, the files and DCE_RESULT
txt8 = dce_report(rg);
fC8 = dce_export(rC8, tmp, 'Name', 'crit', 'Verbose', false);
jsC8 = jsondecode(fileread(fC8.json));
WtC8 = readtable(fC8.xlsx, 'Sheet', 'WTP');
MoC8 = readtable(fC8.xlsx, 'Sheet', 'Models');
fid8 = fopen(fullfile(tmp, 'crit_spec.json'), 'w');
fprintf(fid8, '%s', jsonencode(gC8));
fclose(fid8);
txc8 = evalc('sC8 = dce_cli(fullfile(tmp, ''crit_spec.json''), fullfile(tmp, ''crit_cli''), ''Restarts'', 2, ''Kicks'', 12);');
lines8 = splitlines(strtrim(txc8));
jc8 = jsondecode(extractAfter(char(lines8(end)), 'DCE_RESULT '));
T = add(T, 'criteria', 'Results always hold the S-error and, with a cost coefficient, the C-error and the table of the willingness to pay', ...
    all(isfield(rg.models, {'Serror', 'SerrorFixed', 'SerrorStat', 'Sweakest', 'Cerror', 'CerrorFixed', 'CerrorStat', 'costCoefficient', 'wtp', 'criterionName'})) && ...
    strcmp(rg.models.costCoefficient, 'b_cost') && height(rg.models.wtp) == 3 && ...
    isequal(rg.models.wtp.Properties.VariableNames, {'Ratio', 'Parameter', 'Value', 'SE', 'tRatio', 'Replications', 'SEatSerror', 'Weight'}) && ...
    max(abs(rg.models.wtp.SEatSerror - rg.models.wtp.SE / sqrt(rg.models.Serror))) < 1e-12 && ...
    max(abs(rg.models.wtp.Replications - (1.96 * rg.models.wtp.SE ./ rg.models.wtp.Value).^2)) < 1e-9, '');
T = add(T, 'criteria', 'The report, the workbook, the JSON file and DCE_RESULT show them', ...
    contains(txt8, sprintf('S-error %.5g:', rg.models.Serror)) && contains(txt8, sprintf('C-error %.6g:', rg.models.Cerror)) && ...
    contains(txt8, 'WTP = -b / b_cost') && contains(dce_report(rC8), 'Criterion of this model: C-error') && ...
    abs(jsC8.models.Cerror - rC8.models.Cerror) < 1e-9 && numel(jsC8.models.wtp) == 3 && strcmp(jsC8.models.wtp(1).Ratio, '-b_q[1] / b_cost') && ...
    height(WtC8) == 3 && abs(WtC8.SE_N1(3) - rC8.models.wtp.SE(3)) < 1e-9 && abs(MoC8.Serror(1) - rC8.models.Serror) < 1e-9 && abs(MoC8.Cerror(1) - rC8.models.Cerror) < 1e-6 && ...
    strcmp(jc8.criterion, 'c') && abs(jc8.models.Cerror - rC8.models.Cerror) < 1e-9 && abs(jc8.models.Serror - rC8.models.Serror) < 1e-9 && ...
    strcmp(jc8.models.weakest, rC8.models.Sweakest) && jc8.models.SerrorAtPriorMeans == jc8.models.Serror && strcmp(jc8.models.SerrorStat, 'fixed') && numel(jc8.models.wtp) == 3 && strcmp(jc8.models.costCoefficient, 'b_cost') && sC8.ok, '');
cgC8 = dce_check(gC8);
T = add(T, 'criteria', 'dce_check shows the criterion and the willingness to pay that the priors imply', ...
    strcmp(cgC8.models{1}.criterion, 'c') && numel(cgC8.models{1}.wtp) == 3 && contains(cgC8.models{1}.wtp{2}, 'b_q[2]: -(0.6) / (-0.03) = 20'), cgC8.models{1}.wtp{2});
% the declaration of the ratios
gd8 = g;
gd8.wtp = struct('cost', 'b_cost', 'parameters', {{'b_acc', 'b_q[2]'}}, 'weights', [2 1]);
ed8 = dce_evaluate(gd8, rg.design, 'Verbose', 0);
T = add(T, 'criteria', 'wtp.parameters and wtp.weights choose and weight the ratios; a name without a level stands for all levels', ...
    isequal(ed8.models.wtp.Parameter', {'b_acc', 'b_q[2]'}) && isequal(ed8.models.wtp.Weight', [2 1]) && ...
    abs(ed8.models.Cerror - (2 * ed8.models.wtp.SE(1)^2 + ed8.models.wtp.SE(2)^2)) < 1e-9 * ed8.models.Cerror && ...
    isequal(dd_compile(setfield(g, 'wtp', struct('cost', 'b_cost', 'parameters', 'b_q'))).model.wtp.num, [1 2]) && ...
    isequal(dd_compile(setfield(g, 'wtp', 'b_cost')).model.wtp.num, [1 2 3]), ''); %#ok<SFLD>
bad8 = {struct('cost', 'b_price'), 'dce:spec:wtp'; struct('cost', 'b_q'), 'dce:spec:wtp'; struct('cost', 'asc_sq'), 'dce:spec:wtp'; ...
    struct('cost', 'b_cost', 'parameters', {{'b_x'}}), 'dce:spec:wtp'; struct('cost', 'b_cost', 'parameters', {{'b_cost'}}), 'dce:spec:wtp'; ...
    struct('cost', 'b_cost', 'weights', [1 2]), 'dce:spec:wtp'; struct('cost', 'b_cost', 'parameters', {{'b_q', 'b_acc'}}, 'weights', 1), 'dce:spec:wtp'; ...
    struct('cost', 'b_cost', 'ratios', 1), 'dce:spec:unknownField'; struct('parameters', {{'b_q'}}), 'dce:spec:wtp'; 5, 'dce:spec:wtp'};
okW8 = true;
for i = 1:size(bad8, 1)
    okW8 = okW8 && throws(@() dce_check(setfield(g, 'wtp', bad8{i, 1})), bad8{i, 2}); %#ok<SFLD>
end
gp8 = g;
gp8.model.priors.b_cost = 0.03;
gp8.wtp = 'b_cost';
gi8 = g;
gi8.model.utility.a = [ug ' + b_cost*cost*access'];
gi8.wtp = 'b_cost';
gn8 = g;
gn8.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
gn8.model.utility = struct('a', 'b_q.dummy*quality + b_acc*access + b_x*cost', 'b', 'b_q.dummy*quality + b_acc*access + b_x*cost', 'sq', 'asc_sq');
gn8.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_x', 0, 'asc_sq', 0.2);
T = add(T, 'criteria', 'A bad wtp is an error that says what is wrong: unknown names, a cost coefficient that is coded, positive or in an interaction, weights', ...
    okW8 && throws(@() dce_check(gp8), 'dce:spec:wtp') && throws(@() dce_check(gi8), 'dce:spec:wtp') && ...
    throws(@() dce_check(setfield(g, 'criterion', 'w')), 'dce:spec:criterion') && throws(@() dce_check(setfield(gn8, 'criterion', 'c')), 'dce:spec:wtp') && ...
    throws(@() dce_check(setfield(setfield(g, 'model', setfield(g.model, 'priors', struct())), 'criterion', 's')), 'dce:spec:criterion'), ''); %#ok<SFLD>
% no cost coefficient, or more than one candidate: no C-error, and a note says why
en8 = dce_evaluate(gn8, rg.design, 'Verbose', 0);
g28 = g;
g28.model.utility.b = 'b_q.dummy*quality + b_acc*access + b_cost2*cost';
g28.model.priors.b_cost2 = -0.02;
e28 = dce_evaluate(g28, rg.design, 'Verbose', 0);
T = add(T, 'criteria', 'Without a cost coefficient, or with two candidates, the C-error stays empty and a note says why', ...
    isempty(en8.models.Cerror) && isempty(en8.models.wtp) && isempty(en8.models.costCoefficient) && any(contains(en8.notes, 'no C-error and no willingness to pay are reported, because the prior of b_x is not negative')) && ...
    isempty(e28.models.Cerror) && any(contains(e28.notes, 'more than one coefficient looks like a cost coefficient (b_cost, b_cost2)')) && ~isnan(e28.models.Serror) && ...
    contains(dce_report(en8), 'S-error') && ~contains(dce_report(en8), 'sum of the variances'), '');
% random coefficients: ratios of the middle of the distributions; a lognormal cost coefficient enters with its median
gl8 = g;
gl8.rows = 24;
gl8.blocks = 2;
gl8.model.type = 'rppanel';
gl8.model.utility = struct('a', 'b_q*quality + b_acc*access + b_cost*cost', 'b', 'b_q*quality + b_acc*access + b_cost*cost', 'sq', 'asc_sq');
gl8.model.priors = struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', log(0.03), 'asc_sq', 0.2);
gl8.model.random = struct('b_q', 'normal(0.4)', 'b_cost', '-lognormal(0.5)');
gl8.wtp = 'b_cost';
rl8 = dce_design(gl8, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'EvalPanelRespondents', 500, 'EvalNoiseReps', 0);
ml8 = rl8.models;
Jl8 = numJ8(@(th) -th(1:2) / (-exp(th(3))), ml8.prior);
vl8 = diag(Jl8 * ml8.avc * Jl8');
T = add(T, 'criteria', 'Panel mixed logit with a lognormal cost coefficient: ratios to its median, variances by the delta method over means and spreads', ...
    max(abs(ml8.wtp.Value - [0.5; 0.4] / 0.03)) < 1e-9 && max(abs(ml8.wtp.SE ./ sqrt(vl8) - 1)) < 1e-7 && abs(ml8.Cerror / sum(vl8) - 1) < 1e-7 && ...
    abs(ml8.Serror / max(ml8.Sestimate) - 1) < 1e-9 && any(strcmp(ml8.Sweakest, ml8.parameters)) && any(contains(rl8.notes, 'the ratios are those of the middle of the distributions')), ...
    sprintf('C-error %.5g, S-error %.4g (%s)', ml8.Cerror, ml8.Serror, ml8.Sweakest));
% the Laplace surrogate of the panel model in the search: derivative of both criteria
ol8 = dd_options(struct(), 'LaplaceDraws', 64);
Cl8 = dd_searchmodel(dd_compile(gl8), ol8);
[dl8, Cl8] = dd_draws(Cl8, 1, 1, 1, 'sobol', 0);
Ml8 = Cl8.model;
rsL8 = RandStream('mrg32k3a', 'Seed', 3);
Ila = sum(dd_rowinfo(Ml8, dd_X(Ml8, dd_initial(Cl8, rsL8)), dl8), 3);
Ilb = sum(dd_rowinfo(Ml8, dd_X(Ml8, dd_initial(Cl8, rsL8)), dl8), 3);
w8 = zeros(1, 0);
for cr8 = 'cs'
    Gt8 = dd_critgrad(Ila, Ml8, cr8, dl8);
    slope8 = sum(Gt8 .* reshape(Ilb - Ila, size(Gt8)), 'all');
    num8 = (dd_crit(Ila + 1e-6 * (Ilb - Ila), Ml8, cr8, dl8) - dd_crit(Ila - 1e-6 * (Ilb - Ila), Ml8, cr8, dl8)) / 2e-6;
    w8 = [w8, abs(num8 / slope8 - 1)]; %#ok<AGROW>
end
T = add(T, 'criteria', 'Gradient of the C-error and S-error under the Laplace approximation equals the numerical derivative', all(w8 < 1e-5), sprintf('%.1e ', w8));
if ~quick
    gls8 = gl8;
    gls8.criterion = 's';
    rls8 = dce_design(gls8, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'EvalPanelRespondents', 500);
    T = add(T, 'criteria', 'Panel mixed logit searched on the S-error: a design that passes its checks, with a lower S-error than the search on the D-error', ...
        rls8.checks.constraintsOK && strcmp(rls8.models.criterionName, 's') && rls8.models.criterion == rls8.models.Serror && rls8.models.Serror < rl8.models.Serror, ...
        sprintf('%.4g vs %.4g', rls8.models.Serror, rl8.models.Serror));
    % the noise of the simulated criterion is that of the criterion of the model (dd_evalnoise)
    pg8 = rls8.models.panelIntegration;
    T = add(T, 'criteria', 'Panel mixed logit searched on the S-error: the noise figure of the simulated criterion is that of the S-error', ...
        strcmp(pg8.seMethod, 'repetitions') && isfinite(pg8.se) && pg8.se > 0 && pg8.repetitions.criterion(1) == rls8.models.Serror && ...
        pg8.repetitions.criterionFixed(1) == rls8.models.SerrorFixed && abs(pg8.se - std(pg8.repetitions.criterion) / mean(pg8.repetitions.criterion)) < 1e-12 && ...
        ~isequal(pg8.repetitions.criterion, pg8.repetitions.Derror) && contains(dce_report(rls8), 'one evaluation of the S-error has a relative standard deviation'), ...
        sprintf('%.1f%% from %d evaluations', 100 * pg8.se, numel(pg8.repetitions.criterion)));
end
if ~quick
    % the cross-sectional mixed logit, and the other surrogates of the panel model in the search
    gr8 = gl8;
    gr8.model.type = 'rp';
    gr8.criterion = 'c';
    rr8 = dce_design(gr8, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'RandomDraws', 64, 'EvalRandomDraws', 200);
    mr8 = rr8.models;
    Jr8 = numJ8(@(th) -th(1:2) / (-exp(th(3))), mr8.prior);
    okS8 = abs(mr8.Cerror / sum(diag(Jr8 * mr8.avc * Jr8')) - 1) < 1e-7 && rr8.checks.constraintsOK && mr8.criterion == mr8.Cerror;
    for su8 = {'mnl', 'rp'}
        rsu8 = dce_design(setfield(gl8, 'criterion', 's'), 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'PanelSurrogate', su8{1}, 'PanelPolish', 0, ...
            'RandomDraws', 64, 'EvalPanelRespondents', 500, 'EvalNoiseReps', 0); %#ok<SFLD>
        okS8 = okS8 && rsu8.checks.constraintsOK && isfinite(rsu8.models.Serror) && rsu8.models.criterion == rsu8.models.Serror;
    end
    T = add(T, 'criteria', 'Cross-sectional mixed logit on the C-error; panel model on the S-error with the surrogates ''mnl'' and ''rp''', okS8, ...
        sprintf('C-error %.5g, S-error %.4g with ''rp''', mr8.Cerror, rsu8.models.Serror));
end
% Bayesian priors: every draw has its own ratios and t-ratios. Their means over a prior that reaches zero do not exist, so
% the median is the default statistic of a model with one of these criteria, and the statistic of the S-error and C-error
% that every other model reports.
gb8 = g;
gb8.model.priors.b_cost = 'N(-0.03, 0.008)';
gb8.model.priors.b_acc = 'N(0.3, 0.1)';
gbm8 = gb8;
gbm8.model.stat = 'mean';
gbm8.criterion = 'c';
gbx8 = rmfield(gb8, 'model');
gbx8.models = {gb8.model, setfield(gb8.model, 'criterion', 's')}; %#ok<SFLD>
cbd8 = dd_compile(gb8);
cbc8 = dd_compile(setfield(gb8, 'criterion', 'c')); %#ok<SFLD>
cbs8 = dd_compile(setfield(gb8, 'criterion', 's')); %#ok<SFLD>
cbm8 = dd_compile(gbm8);
cbx8 = dd_compile(gbx8);
T = add(T, 'criteria', 'Bayesian priors: the median is the default statistic of a model with criterion ''c'' or ''s'', and a note says so; ''d'' keeps the mean and an explicit ''mean'' stands', ...
    strcmp(cbd8.model.stat, 'mean') && strcmp(cbc8.model.stat, 'median') && strcmp(cbs8.model.stat, 'median') && strcmp(cbm8.model.stat, 'mean') && ...
    isequal({cbx8.model.stat}, {'mean', 'median'}) && any(contains(cbc8.notes, 'is summarised by the median over the prior draws, because stat was not given')) && ...
    any(contains(cbs8.notes, 'the S-error, is summarised by the median')) && ~any(contains(cbd8.notes, 'median')) && ...
    any(contains(cbm8.notes, 'stat = ''median'' is the robust summary')) && ~any(contains(cbm8.notes, 'stat was not given')), '');
ebd8 = dce_evaluate(gb8, rg.design, 'Verbose', 0, 'EvalBayesDraws', 256);
mb8 = ebd8.models;
txb8 = dce_report(ebd8);
fb8 = dce_export(ebd8, tmp, 'Name', 'crit_bayes', 'Formats', {'xlsx'}, 'Verbose', false);
Mb8 = readtable(fb8.xlsx, 'Sheet', 'Models');
T = add(T, 'criteria', 'A model with criterion ''d'' and Bayesian priors reports the medians of the S-error and C-error over the prior draws, with the values at the prior means; its D-error stays the mean', ...
    strcmp(mb8.stat, 'mean') && mb8.Derror == mb8.bayes.mean && mb8.Serror == mb8.bayes.Serror.median && mb8.Cerror == mb8.bayes.Cerror.median && ...
    strcmp(mb8.SerrorStat, 'median') && strcmp(mb8.CerrorStat, 'median') && mb8.bayes.Cerror.mean > mb8.Cerror && mb8.bayes.Serror.mean > mb8.Serror && ...
    contains(txb8, sprintf('S-error %.5g (median over the prior draws; at the prior means %.5g)', mb8.Serror, mb8.SerrorFixed)) && ...
    contains(txb8, sprintf('C-error %.6g (median over the prior draws; at the prior means %.5g)', mb8.Cerror, mb8.CerrorFixed)) && ...
    abs(Mb8.Serror(1) - mb8.Serror) < 1e-9 && abs(Mb8.SerrorAtPriorMeans(1) - mb8.SerrorFixed) < 1e-9 && abs(Mb8.CerrorAtPriorMeans(1) - mb8.CerrorFixed) < 1e-6 && ...
    ~any(contains({ebd8.advice.text}, 'over the prior draws as its criterion')), ...
    sprintf('S-error %.4g (mean %.4g), C-error %.5g (mean %.4g)', mb8.Serror, mb8.bayes.Serror.mean, mb8.Cerror, mb8.bayes.Cerror.mean));
ebc8 = dce_evaluate(gbm8, rg.design, 'Verbose', 0, 'EvalBayesDraws', 256);
mc8 = ebc8.models;
T = add(T, 'criteria', 'An explicit mean of the C-error as the criterion: it is reported as such, and the advice warns when it rests on the largest 1% of the prior draws', ...
    mc8.Cerror == mc8.bayes.Cerror.mean && mc8.criterion == mc8.Cerror && strcmp(mc8.CerrorStat, 'mean') && strcmp(mc8.SerrorStat, 'median') && mc8.Serror == mc8.bayes.Serror.median && ...
    mc8.bayes.Cerror.topShare > 0.2 && any(strcmp({ebc8.advice.level}, 'warning') & contains({ebc8.advice.text}, 'has the mean C-error over the prior draws as its criterion')) && ...
    contains(dce_report(ebc8), sprintf('C-error %.6g (mean over the prior draws; at the prior means %.5g)', mc8.Cerror, mc8.CerrorFixed)) && contains(dce_report(ebc8), 'read the median'), ...
    sprintf('%.0f%% of the mean', 100 * mc8.bayes.Cerror.topShare));
if ~quick
    rb8 = dce_design(setfield(gb8, 'criterion', 'c'), 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BayesDraws', 32, 'EvalBayesDraws', 256); %#ok<SFLD>
    rbd8 = dce_design(gb8, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BayesDraws', 32, 'EvalBayesDraws', 256);
    T = add(T, 'criteria', 'Bayesian priors: the design searched on ''c'' is reported with the median C-error over the draws; in this example lower than the median C-error of the D-optimal design', ...
        strcmp(rb8.models.stat, 'median') && rb8.models.Cerror == rb8.models.bayes.Cerror.median && rb8.models.criterion == rb8.models.Cerror && ...
        strcmp(rbd8.models.stat, 'mean') && strcmp(rbd8.models.CerrorStat, 'median') && rb8.models.Cerror < rbd8.models.Cerror && ...
        rb8.models.bayes.Cerror.mean > rb8.models.Cerror && rb8.models.Serror == rb8.models.bayes.Serror.median && ...
        ~any(contains({rb8.advice.text}, 'over the prior draws as its criterion')) && any(contains(rb8.notes, 'because stat was not given')), ...
        sprintf('median %.5g (D-optimal %.5g), mean %.5g', rb8.models.Cerror, rbd8.models.Cerror, rb8.models.bayes.Cerror.mean));
end
% weights 'relative': every ratio weighted by 1 / value^2 at the prior means, the same weights for every prior draw
gq8 = g;
gq8.wtp = struct('cost', 'b_cost', 'weights', 'relative');
eq8 = dce_evaluate(gq8, rg.design, 'Verbose', 0);
wq8 = eq8.models.wtp;
gq8.criterion = 'c';
gq8.model.priors.b_acc = 0.02;                           % ratios 11.7, 20 and 0.67 at the prior means
aq8 = dce_check(gq8);
au8 = dce_check(rmfield(gq8, 'wtp'));
ad8 = dce_check(rmfield(setfield(gq8, 'criterion', 'd'), 'wtp')); %#ok<SFLD>
gqb8 = gq8;
gqb8.model.priors.b_cost = 'N(-0.03, 0.004)';
Cq8 = dd_compile(gqb8);
Mq8 = Cq8.model;
dq8 = dd_draws(Cq8, 9, 1, 1, 'sobol', 0);
Iq8 = sum(dd_rowinfo(Mq8, dd_X(Mq8, Da8), dq8), 3);
[~, fq8] = dd_crit(Iq8, Mq8, 'c', dq8);
Jq8 = numJ8(@(b) -b(1:3) / b(4), dq8.B(:, 2));
T = add(T, 'criteria', 'wtp.weights = ''relative'': weights 1 / value^2 at the prior means, also for every prior draw; the C-error is then the sum of the squared relative standard errors', ...
    max(abs(wq8.Weight .* wq8.Value.^2 - 1)) < 1e-12 && abs(eq8.models.Cerror / sum((wq8.SE ./ wq8.Value).^2) - 1) < 1e-9 && ...
    any(contains(eq8.notes, 'wtp.weights = ''relative''')) && contains(dce_report(eq8), 'weighted sum of the variances') && ...
    max(abs(Mq8.wtp.w .* ([0.35; 0.6; 0.02] / 0.03).^2 - 1)) < 1e-12 && abs(fq8(2) / sum(Mq8.wtp.w .* diag(Jq8 / Iq8(:, :, 1, 2) * Jq8')) - 1) < 1e-7 && ...
    contains(aq8.models{1}.wtp{3}, 'Weight in the C-error: 2.25 (1 / value^2)') && ...
    throws(@() dce_check(setfield(g, 'wtp', struct('cost', 'b_cost', 'weights', 'equal'))), 'dce:spec:wtp') && ...
    throws(@() dce_check(setfield(gz8, 'wtp', struct('cost', 'b_cost', 'parameters', {{'b_q', 'b_acc'}}, 'weights', 'relative'))), 'dce:spec:wtp'), ...
    sprintf('C-error %.4g', eq8.models.Cerror)); %#ok<SFLD>
T = add(T, 'criteria', 'Criterion ''c'' without weights and ratios more than a factor of 10 apart: the advice suggests ''relative''; not with weights, and not for ratios of similar size', ...
    any(strcmp({au8.advice.level}, 'suggestion') & contains({au8.advice.text}, 'differ by a factor of 30 in absolute size (b_q[2]: 20; b_acc: 0.6667)')) && ...
    ~any(contains({aq8.advice.text}, 'without weights')) && ~any(contains({cgC8.advice.text}, 'without weights')) && ...
    ~any(contains({ad8.advice.text}, 'without weights')), '');
% Ngene scripts that ask for these criteria
ngc8 = ['design ;alts = a*, b* ;rows = 12 ;eff = (mnl,wtp(mywtp)) ;wtp = mywtp(proc,stor/COST) ' ...
    ';model: U(a) = proc.dummy[0.2|0.4] * processor[1,2,0] + stor[0.001] * storage[256,512,1024] + cost[-0.002] * price[1200,1500,1800] / ' ...
    'U(b) = proc.dummy * processor + stor * storage + cost * price $'];
n18 = dce_ngene(ngc8);
n28 = dce_ngene(strrep(strrep(ngc8, '(mnl,wtp(mywtp))', '50*(mnl,d) + (mnl,s(2.58))'), ';wtp = mywtp(proc,stor/COST) ', ''), 'Emulate', true);
n38 = dce_ngene(strrep(strrep(ngc8, '(mnl,wtp(mywtp))', '(mnl,d) + 2*(mnl,wtp(mywtp))'), 'mywtp(proc,stor/COST)', 'mywtp(*/cost)'));
[n48, nt48] = dce_ngene(strrep(ngc8, '(mnl,wtp(mywtp))', '(mnl,d)'));
ngb8 = strrep(strrep(ngc8, '(mnl,wtp(mywtp))', '(mnl,s)'), 'cost[-0.002]', 'cost[(n,-0.002,0.0004)]');
T = add(T, 'ngene', 'Ngene scripts with the measures s and wtp(name): criterion, ratios of ;wtp, weighted sums of measures of one model', ...
    strcmp(n18.criterion, 'c') && isequal(n18.wtp, struct('cost', 'cost', 'parameters', {{'proc', 'stor'}})) && isequal(dd_compile(n18).model.wtp.num, [1 2 3]) && ...
    numel(n28.models) == 2 && strcmp(n28.models{2}.criterion, 's') && ~isfield(n28.models{1}, 'criterion') && isequal({n28.models{1}.name, n28.models{2}.name}, {'MNL-d', 'MNL-s'}) && ...
    abs(n28.weights(1) - 50) < 1e-12 && abs(n28.weights(2) - (2.58 / 1.96)^2) < 1e-12 && n28.search.Normalize == false && ...
    strcmp(n38.models{2}.criterion, 'c') && isequal(n38.models{1}.wtp, struct('cost', 'cost')) && isequal(n38.weights, [1 1]) && ...
    ~isfield(n48, 'wtp') && any(contains(nt48, 'Ignored Ngene properties: ;wtp')) && ...
    strcmp(dce_ngene(ngb8).model.stat, 'median') && strcmp(dce_ngene(ngb8, 'Emulate', true).model.stat, 'fixed') && ...
    strcmp(dce_ngene(strrep(ngb8, '(mnl,s)', '(mnl,s,mean)')).model.stat, 'mean') && strcmp(dce_ngene(strrep(ngb8, '(mnl,s)', '(mnl,d)')).model.stat, 'mean') && ...
    throws(@() dce_ngene(strrep(ngc8, 'mywtp(proc', 'other(proc')), 'dce:ngene:syntax') && throws(@() dce_ngene(strrep(ngc8, 'stor/COST', 'stor/nothing')), 'dce:ngene:syntax'), '');


% ======================= 9. noise of simulated panel D-errors ====================================
% (checks of this feature go between this line and the next section)
% The criterion of a panel model is simulated. The final evaluation is repeated
% with independent draws (EvalNoiseReps) and the spread of the values is
% reported; the reported values themselves stay those of the seed.
n9 = struct('alternatives', {{'a', 'b'}}, 'dominance', false);
n9.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
n9.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), 'priors', struct('bx', 0.5, 'bp', -0.4), 'random', struct('bx', 'normal(0.4)'));
V9 = [0 1 2 3; 1 2 0 1; 2 3 1 2; 0 2 1 1; 2 1 0 3; 1 3 2 2; 0 3 2 1; 1 1 0 2; 2 2 1 3; 0 2 2 3; 1 3 0 1; 2 1 1 2];
b9 = kron((1:3)', ones(4, 1));
ev9 = @(s, varargin) dce_evaluate(s, V9, 'Blocks', b9, 'Verbose', 0, varargin{:});
e9 = ev9(n9);
e9b = ev9(n9);
e90 = ev9(n9, 'EvalNoiseReps', 0);
g9 = e9.models.panelIntegration;
T = add(T, 'noise', 'Panel model: the noise of one evaluation is estimated, reproducibly for a seed', ...
    strcmp(g9.seMethod, 'repetitions') && g9.se > 0 && g9.se < 0.01 && isequal(g9.se, e9b.models.panelIntegration.se) && ...
    isequal(g9.repetitions.Derror, e9b.models.panelIntegration.repetitions.Derror), sprintf('%.3f%% (%.3f%% to %.3f%%)', 100 * g9.se, 100 * g9.seInterval));
T = add(T, 'noise', 'EvalNoiseReps = 0 switches the repetitions off; the reported values are the same with and without them', ...
    isequal(e90.models.Derror, e9.models.Derror) && isequal(e90.models.Aerror, e9.models.Aerror) && isequal(e90.models.information, e9.models.information) && ...
    isequal(e90.models.se, e9.models.se) && isequal(e90.objective, e9.objective) && isnan(e90.models.panelIntegration.se) && ...
    strcmp(e90.models.panelIntegration.seMethod, 'none') && isempty(e90.models.panelIntegration.repetitions), '');
e94 = ev9(n9, 'EvalNoiseReps', 4);
g94 = e94.models.panelIntegration;
T = add(T, 'noise', 'Two repetitions by default: three evaluations, the reported one first; the 95% interval is that of a standard deviation with as many degrees of freedom', ...
    g9.repetitions.count == 2 && g9.repetitions.evaluations == 3 && g9.repetitions.df == 2 && max(abs(g9.repetitions.factor95 - [0.52066 6.28474])) < 1e-4 && ...
    g94.repetitions.df == 4 && max(abs(g94.repetitions.factor95 - [0.59914 2.87357])) < 1e-4 && isequal(g94.repetitions.Derror(1:3), g9.repetitions.Derror) && ...
    isequal(g9.repetitions.Derror(1), e9.models.Derror) && g9.repetitions.seeds(1) == e9.seed && ...
    abs(g9.se - std(g9.repetitions.Derror) / mean(g9.repetitions.Derror)) < 1e-14 && max(abs(g9.seInterval - g9.se * g9.repetitions.factor95)) < 1e-14 && ...
    isequal(g9.se, g9.seFixed), sprintf('factors %.3f and %.3f; with 4 repetitions %.3f and %.3f', g9.repetitions.factor95, g94.repetitions.factor95));
ek9 = ev9(n9, 'Seed', g9.repetitions.seeds(3), 'EvalNoiseReps', 0);
T = add(T, 'noise', 'A repetition is exactly the evaluation with its seed', ...
    isequal(ek9.models.Derror, g9.repetitions.Derror(3)) && isequal(ek9.models.Aerror, g9.repetitions.Aerror(3)), '');
d9 = arrayfun(@(sd) getfield(getfield(ev9(n9, 'Seed', sd, 'EvalNoiseReps', 0), 'models'), 'Derror'), 101:112); %#ok<GFLD>
e911 = ev9(n9, 'EvalNoiseReps', 11);
sp9 = std(d9) / mean(d9);
T = add(T, 'noise', 'The figure from 11 repetitions is within a factor of 2.5 of the spread over 12 other seeds', ...
    e911.models.panelIntegration.se > sp9 / 2.5 && e911.models.panelIntegration.se < sp9 * 2.5 && isequal(e911.models.Derror, e9.models.Derror), ...
    sprintf('%.3f%% against %.3f%%', 100 * e911.models.panelIntegration.se, 100 * sp9));
% noisy on purpose: the choice sequences are simulated with few respondents
en9 = ev9(n9, 'PanelExactMax', 1, 'EvalPanelRespondents', 150);
gn9 = en9.models.panelIntegration;
txt9 = dce_report(en9);
warn9 = 'one evaluation of it has a relative standard deviation of';
T = add(T, 'noise', 'Above 1% the advice warns and says to compare designs on the same seed; below it does not; the report has the line', ...
    gn9.se > 0.01 && any(contains({en9.advice.text}, warn9) & contains({en9.advice.text}, 'with the same Seed and the same numbers of draws') & ...
    strcmp({en9.advice.level}, 'warning')) && ~any(contains({e9.advice.text}, warn9)) && ...
    contains(txt9, 'Simulation noise: one evaluation of the D-error has a relative standard deviation of') && ~contains(dce_report(e90), 'Simulation noise'), ...
    sprintf('%.1f%% (%.1f%% to %.1f%%)', 100 * gn9.se, 100 * gn9.seInterval));
% Bayesian priors: the figure of the reported (Bayesian) value and the figure at the prior means
nb9 = n9;
nb9.model.priors.bx = 'N(0.5,0.2)';
eb9 = ev9(nb9, 'PanelBayesDraws', 4, 'EvalNoiseReps', 3);
gb9 = eb9.models.panelIntegration;
T = add(T, 'noise', 'Bayesian priors: noise of the reported Bayesian value and of the value at the prior means', ...
    isfinite(gb9.se) && isfinite(gb9.seFixed) && gb9.se ~= gb9.seFixed && isequal(gb9.repetitions.Derror(1), eb9.models.Derror) && ...
    isequal(gb9.repetitions.DerrorFixed(1), eb9.models.DerrorFixed) && isequal(gb9.repetitions.criterion, gb9.repetitions.Derror) && ...
    isequal(gb9.repetitions.criterionFixed, gb9.repetitions.DerrorFixed) && contains(dce_report(eb9), '; at the prior means '), ...
    sprintf('%.2f%%, at the prior means %.2f%%', 100 * gb9.se, 100 * gb9.seFixed));
% the A-error as criterion; a model without simulation beside the panel model; DCE_RESULT
na9 = n9;
na9.criterion = 'a';
ea9 = ev9(na9, 'EvalNoiseReps', 2);
nm9 = rmfield(n9, 'model');
nm9.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', n9.model.utility, 'priors', n9.model.priors), setfield(n9.model, 'name', 'MXL')}; %#ok<SFLD>
tmp9 = tempname;
mkdir(tmp9);
clean9 = onCleanup(@() rmdir(tmp9, 's'));
writetable(e9.design, fullfile(tmp9, 'cards.csv'));
em9 = dce_evaluate(nm9, fullfile(tmp9, 'cards.csv'), 'Verbose', 0, 'EvalNoiseReps', 2);
txt = evalc('s9 = dce_cli(nm9, fullfile(tmp9, ''out''), ''Evaluate'', fullfile(tmp9, ''cards.csv''), ''EvalNoiseReps'', 2);');
T = add(T, 'noise', 'The figure belongs to the criterion (A-error if that is optimised); absent for a model without simulation; in DCE_RESULT', ...
    isequal(ea9.models.panelIntegration.se, ea9.models.panelIntegration.repetitions.relSD.Aerror) && contains(dce_report(ea9), 'one evaluation of the A-error') && ...
    isempty(em9.models(1).panelIntegration) && isfinite(em9.models(2).panelIntegration.se) && isempty(s9.models(1).simulationSE) && ...
    isequal(s9.models(2).simulationSE, em9.models(2).panelIntegration.se) && isequal(s9.models(2).simulationSEInterval, em9.models(2).panelIntegration.seInterval) && ...
    s9.models(2).simulationSEEvaluations == 3 && contains(txt, '"simulationSE":') && isequal(em9.models(1).Derror, getfield(getfield(ev9(nm9, 'EvalNoiseReps', 0), 'models', {1}), 'Derror')), ''); %#ok<GFLD>
T = add(T, 'noise', 'EvalNoiseReps must be a non-negative integer', ...
    throws(@() ev9(n9, 'EvalNoiseReps', -1), 'dce:options:value') && throws(@() ev9(n9, 'EvalNoiseReps', 1.5), 'dce:options:value'), '');
clear clean9


% ======================= 10. simulation of the survey with a mixed logit =========================
% (checks of this feature go between this line and the next section)
% the simulated log-likelihood against a direct computation, and its analytic gradient against
% numerical derivatives: four distributions, a panel in two blocks of unequal size, and a cross-section
sx = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 2, 'balance', 'none', 'dominance', false);
sx.attributes = struct('x', [0 1 2], 'q', [0 1], 'cost', [1 2 3]);
ux = 'b_x*x + b_q*q + b_c*cost';
sx.model = struct('type', 'rppanel', 'utility', struct('a', ux, 'b', ux, 'sq', 'asc'), ...
    'priors', struct('b_x', 0.5, 'b_q', 0.4, 'b_c', log(0.6), 'asc', 0.3), ...
    'random', struct('b_x', 'normal(0.4)', 'b_q', 'uniform(0.5)', 'b_c', '-lognormal(0.5)', 'asc', 'triangular(0.6)'));
rsx = RandStream('mt19937ar', 'Seed', 3);
Vx = [randi(rsx, 3, 12, 1) - 1, randi(rsx, 2, 12, 1) - 1, randi(rsx, 3, 12, 1), randi(rsx, 3, 12, 1) - 1, randi(rsx, 2, 12, 1) - 1, randi(rsx, 3, 12, 1)];
bx = repelem([1; 2], [7; 5]);
Cx = dd_compile(sx, true, [7; 5]);
Mq = Cx.model(1);
Xx = dd_X(Mq, dd_tolevels(Cx, Vx, 'The design'));
nx = [21; 13];
Kx = dd_mxlsetup(Cx, 1, Xx, bx, nx, 64, 1, 'sobol', 4);
Yx = {randi(rsx, 3, 7, 21), randi(rsx, 3, 5, 13)};
Wx = {randi(rsx, 3, 1, 21), randi(rsx, 3, 1, 13)};         % respondents counted one to three times
thx = [Mq.b0; Mq.s0(Mq.ridx)] .* (1 + 0.1 * randn(rsx, Mq.Pt, 1));
hx = 1e-6;
% the log-likelihood of every respondent at thx and at thx +- hx in every parameter, computed sequence by sequence
lx = zeros(sum(nx), 2 * Mq.Pt + 1);
for c = 1:2 * Mq.Pt + 1
    tc = thx;
    if c > 1
        tc(ceil((c - 1) / 2)) = tc(ceil((c - 1) / 2)) + hx * (2 * mod(c, 2) - 1);
    end
    i0 = 0;
    for b = 1:2
        rowsB = find(bx == b);
        for i = 1:nx(b)
            pd = softmaxP(Xx(:, :, rowsB), betas(Mq, tc, Kx.eta(:, :, mod(i - 1, 4) + 1)));      % J-by-1-by-T-by-draws
            L = 1;
            for t = 1:numel(rowsB)
                L = L .* pd(Yx{b}(t, i), 1, t, :);
            end
            lx(i0 + i, c) = log(mean(L));
        end
        i0 = i0 + nx(b);
    end
end
[llx, gx, Bx, essx] = dd_mxlloglik(Mq, Kx, Yx, thx);
[llw, gw, Bw] = dd_mxlloglik(Mq, Kx, Yx, thx, Wx);
Sx = (lx(:, 3:2:end) - lx(:, 2:2:end)) / (2 * hx);            % numerical scores of the respondents
wx = [Wx{:}]';
T = add(T, 'simulate', 'Simulated log-likelihood of the panel mixed logit (four distributions, 4 sets of draws) = direct computation by respondent', ...
    abs(llx - sum(lx(:, 1))) < 1e-9 * abs(llx) && abs(llw - wx' * lx(:, 1)) < 1e-9 * abs(llw) && Kx.sets == 4 && essx > 1 && essx < 64, ...
    sprintf('%.6f, %.0f effective draws of 64', llx, essx));
eg = max(abs(gx - sum(Sx, 1)') ./ max(abs(gx), 1));
T = add(T, 'simulate', 'Its analytic gradient and the outer product of the scores = numerical derivatives, also with weights', ...
    eg < 1e-6 && relErr(Bx, Sx' * Sx) < 1e-6 && max(abs(gw - Sx' * wx) ./ max(abs(gw), 1)) < 1e-6 && relErr(Bw, Sx' * (wx .* Sx)) < 1e-6, ...
    sprintf('rel. errors %.1e, %.1e', eg, relErr(Bx, Sx' * Sx)));
Cr = Cx;
Cr.model(1).type = 'rp';
Mr = Cr.model(1);
Kr = dd_mxlsetup(Cr, 1, Xx, bx, nx, 200, 1, 'sobol');
cx = randi(rsx, 30, 3, 12);
[llr, gr, Br] = dd_mxlloglik(Mr, Kr, cx, thx);
gnr = zeros(Mr.Pt, 1);
lr0 = 0;
for c = 1:2 * Mr.Pt + 1
    tc = thx;
    if c > 1
        tc(ceil((c - 1) / 2)) = tc(ceil((c - 1) / 2)) + hx * (2 * mod(c, 2) - 1);
    end
    lc = sum(cx .* log(reshape(mean(softmaxP(Xx, betas(Mr, tc, Kr.eta)), 4), 3, 12)), 'all');
    if c == 1
        lr0 = lc;
    else
        gnr(ceil((c - 1) / 2)) = gnr(ceil((c - 1) / 2)) + (2 * mod(c, 2) - 1) * lc / (2 * hx);
    end
end
er = max(abs(gr - gnr) ./ max(abs(gr), 1));
T = add(T, 'simulate', 'The same for the cross-sectional mixed logit', ...
    abs(llr - lr0) < 1e-9 * abs(llr) && er < 1e-6 && all(eig(Br) > 0), sprintf('rel. error of the gradient %.1e', er));

% dce_simulate with the mixed logit estimated: a panel of 6 tasks in each of 3 blocks, two random coefficients
sm = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 18, 'blocks', 3, 'balance', 'none', 'dominance', false);
sm.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
sm.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
sm.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
um = 'b_q*quality + b_acc*access + b_cost*cost';
sm.model = struct('type', 'rppanel', 'utility', struct('a', um, 'b', um, 'sq', 'asc_sq'), ...
    'priors', struct('b_q', 0.6, 'b_acc', 0.5, 'b_cost', -0.04, 'asc_sq', 0.3), 'random', struct('b_q', 'normal(0.8)', 'b_acc', 'normal(1.0)'));
rsq = RandStream('mt19937ar', 'Seed', 10);
Vm = [randi(rsq, 3, 18, 1) - 1, randi(rsq, 2, 18, 1) - 1, 10 * randi(rsq, 4, 18, 1), randi(rsq, 3, 18, 1) - 1, randi(rsq, 2, 18, 1) - 1, 10 * randi(rsq, 4, 18, 1)];
rm = dce_evaluate(sm, Vm, 'Blocks', repelem((1:3)', 6), 'Verbose', 0);
% one large sample, twice: the estimates are at the true values within their standard errors, and both starts find the same maximum
ml = dce_simulate(rm, 'Respondents', 3000, 'Replications', 2, 'Estimate', 'mxl', 'Draws', 500, 'Seed', 2, 'Verbose', 0);
ms = dce_simulate(rm, 'Respondents', 3000, 'Replications', 2, 'Estimate', 'mxl', 'Draws', 500, 'Seed', 2, 'StartValues', 'mnl', 'Verbose', 0);
zl = abs(ml.estimation.estimates - ml.parameters.Truth) ./ ml.estimation.standardErrors;
T = add(T, 'simulate', 'dce_simulate with Estimate ''mxl'': maximum simulated likelihood recovers means and spreads on a sample of 3000 respondents', ...
    ml.converged == 1 && strcmp(ml.estimated, 'mxl') && isequal(ml.parameters.Parameter', rm.models.parameters') && all(zl < 3.5, 'all') && ...
    all(abs(ml.estimation.estimates ./ ml.parameters.Truth - 1) < 0.25, 'all') && ml.estimation.drawSets == 8, sprintf('largest deviation %.2f standard errors', max(zl, [], 'all')));
dl = max(abs(ms.estimation.estimates - ml.estimation.estimates) ./ ml.estimation.standardErrors, [], 'all');
T = add(T, 'simulate', 'Starting from the multinomial logit instead of the true values gives the same estimates and standard errors', ...
    ms.converged == 1 && dl < 1e-3 && max(abs(ms.estimation.standardErrors ./ ml.estimation.standardErrors - 1), [], 'all') < 1e-3 && ...
    strcmp(ms.estimation.startValues, 'mnl'), sprintf('%.1e standard errors apart', dl));
rtm = ml.parameters.MeanSE ./ ml.parameters.PredictedSE;
T = add(T, 'simulate', 'Predicted standard errors of the mixed logit = those of dce_evaluate for the respondents per block; observed-Hessian standard errors agree with them', ...
    max(abs(ml.parameters.PredictedSE ./ (rm.models.se / sqrt(1000)) - 1)) < 1e-9 && all(abs(rtm - 1) < 0.1), sprintf('MeanSE / PredictedSE %.3f-%.3f', min(rtm), max(rtm)));
% reproducible, and the default is still the multinomial logit
m1 = dce_simulate(rm, 'Respondents', 150, 'Replications', 4, 'Estimate', 'auto', 'Draws', 100, 'Cost', 'b_cost', 'Verbose', 0);
m2 = dce_simulate(rm, 'Respondents', 150, 'Replications', 4, 'Estimate', 'mxl', 'Draws', 100, 'Cost', 'b_cost', 'Parallel', false, 'Verbose', 0);
m3 = dce_simulate(rm, 'Respondents', 150, 'Replications', 4, 'Estimate', 'mxl', 'Draws', 200, 'Cost', 'b_cost', 'Verbose', 0);
T = add(T, 'simulate', 'Estimate ''mxl'': the same call gives the same result, ''auto'' takes the type of the model, other draws give slightly other estimates', ...
    isequaln(m1.parameters, m2.parameters) && isequaln(m1.wtp, m2.wtp) && isequaln(m1.estimation.estimates, m2.estimation.estimates) && ...
    ~isequal(m1.parameters.MeanEstimate, m3.parameters.MeanEstimate) && max(abs(m1.parameters.MeanEstimate - m3.parameters.MeanEstimate) ./ m1.parameters.MeanSE) < 0.3 && ...
    m1.estimation.draws == 100 && m1.estimation.drawSets == 1 && height(m1.wtp) == 2 && abs(m1.wtp.Truth(1) - 15) < 1e-12, '');
sn = sm;
sn.model = rmfield(sm.model, 'random');
sn.model.type = 'mnl';
d0 = dce_simulate(rm, 'Respondents', 150, 'Replications', 4, 'Cost', 'b_cost', 'Verbose', 0);
d1 = dce_simulate(rm, 'Respondents', 150, 'Replications', 4, 'Cost', 'b_cost', 'Estimate', 'mnl', 'Verbose', 0);
dA = dce_simulate(sn, rm.design, 'Respondents', 150, 'Replications', 4, 'Estimate', 'auto', 'Verbose', 0);
dM = dce_simulate(sn, rm.design, 'Respondents', 150, 'Replications', 4, 'Verbose', 0);
T = add(T, 'simulate', 'Without Estimate the multinomial logit is estimated, with the numbers of version 0.5.0; ''auto'' on a multinomial logit is the same', ...
    isequaln(d0, d1) && strcmp(d0.estimated, 'mnl') && height(d0.parameters) == 4 && all(isnan(d0.parameters.Coverage)) && ~isfield(d0, 'estimation') && ...
    isequaln(dA, dM) && strcmp(dA.estimated, 'mnl') && max(abs(d0.parameters.MeanEstimate - [0.54427678202315266; 0.51553643680194072; -0.035206845707576206; 0.43178465789297649])) < 1e-12 && ...
    max(abs(dM.parameters.MeanEstimate - [0.65726284411280655; 0.50746115519822488; -0.04160672706273788; 0.33728619319313191])) < 1e-12, ...
    sprintf('%.15g ', d0.parameters.MeanEstimate));
% options that do not fit
T = add(T, 'simulate', 'Estimate, Draws, StartValues and Parallel with values or combinations that do not fit are errors', ...
    throws(@() dce_simulate(rm, 'Estimate', 'probit', 'Verbose', 0), 'dce:simulate:estimate') && ...
    throws(@() dce_simulate(sn, rm.design, 'Estimate', 'mxl', 'Verbose', 0), 'dce:simulate:estimate') && ...
    throws(@() dce_simulate(rm, 'Draws', 200, 'Verbose', 0), 'dce:simulate:estimate') && ...
    throws(@() dce_simulate(rm, 'StartValues', 'mnl', 'Verbose', 0), 'dce:simulate:estimate') && ...
    throws(@() dce_simulate(rm, 'Estimate', 'mxl', 'Draws', 8, 'Verbose', 0), 'dce:simulate:draws') && ...
    throws(@() dce_simulate(rm, 'Estimate', 'mxl', 'Draws', 'many', 'Verbose', 0), 'dce:simulate:draws') && ...
    throws(@() dce_simulate(rm, 'Estimate', 'mxl', 'StartValues', 'zero', 'Verbose', 0), 'dce:simulate:start') && ...
    throws(@() dce_simulate(rm, 'Estimate', 'mxl', 'Parallel', 'yes', 'Verbose', 0), 'dce:simulate:parallel'), '');
sc10 = sm;
sc10.model.random = struct('b_q', 'normal(0.8)', 'b_cost', 'normal(0.01)');
T = add(T, 'simulate', 'Estimate ''mxl'' with a random cost coefficient: Cost is an error that says why', ...
    throws(@() dce_simulate(sc10, rm.design, 'Estimate', 'mxl', 'Cost', 'b_cost', 'Verbose', 0), 'dce:simulate:cost'), '');
% the estimator on its own: choices drawn here, the search started at the truth and with all spreads at zero,
% where the likelihood has a stationary point that is no maximum
Cm = dd_compile(rm.spec, true, [6; 6; 6]);
Mz = Cm.model(1);
Xz = dd_X(Mz, rm.levels);
nz = [400; 400; 400];
Yz = cell(1, 3);
for b = 1:3
    Bz = dd_betas(Mz, Mz.b0, Mz.s0(Mz.ridx), randn(rsq, Mz.Pr, nz(b)));
    Uz = reshape(pagemtimes(Xz(:, :, rm.blocks == b), reshape(Bz, Mz.P, 1, 1, [])), 3, 6, []);
    [~, yz] = max(Uz - log(-log(rand(rsq, 3, 6, nz(b)))), [], 1);
    Yz{b} = reshape(yz, 6, nz(b));
end
Kz = dd_mxlsetup(Cm, 1, Xz, rm.blocks, nz, 500, 1, 'sobol');
thT = [Mz.b0; Mz.s0(Mz.ridx)];
[th1, V1, ok1, f1] = dd_mxlfit(Mz, Kz, Yz, thT);
[th2, ~, ok2, f2] = dd_mxlfit(Mz, Kz, Yz, [Mz.b0; 0; 0]);
[~, gz] = dd_mxlloglik(Mz, Kz, Yz, th1);
T = add(T, 'simulate', 'dd_mxlfit: zero gradient and a positive definite Hessian at the estimates; started with the spreads at zero it finds the same maximum', ...
    ok1 && ok2 && isempty(f1.reason) && max(abs(gz) .* sqrt(diag(V1))) < 1e-3 && all(eig(V1) > 0) && max(abs(abs(th2) - abs(th1)) ./ sqrt(diag(V1))) < 1e-3 && ...
    abs(f1.loglik - f2.loglik) < 1e-6 && all(abs(th1 - thT) < 4 * sqrt(diag(V1))), ...
    sprintf('%d and %d evaluations of the likelihood, %.1e standard errors apart', f1.evaluations, f2.evaluations, max(abs(abs(th2) - abs(th1)) ./ sqrt(diag(V1)))));
% Halton draws (what the toolbox uses without the Statistics and Machine Learning Toolbox)
mh = dce_simulate(setfield(sm, 'search', struct('DrawType', 'halton')), rm.design, 'Respondents', 150, 'Replications', 4, 'Estimate', 'mxl', 'Draws', 200, 'Verbose', 0); %#ok<SFLD>
T = add(T, 'simulate', 'Estimate ''mxl'' with Halton draws: estimated, and close to the estimates with Sobol draws', ...
    strcmp(mh.estimation.drawType, 'halton') && mh.converged == 1 && max(abs(mh.estimation.estimates - m3.estimation.estimates) ./ m3.estimation.standardErrors, [], 'all') < 0.5, ...
    sprintf('at most %.2f standard errors apart', max(abs(mh.estimation.estimates - m3.estimation.estimates) ./ m3.estimation.standardErrors, [], 'all')));
% few respondents and weak heterogeneity: what could not be estimated and the spreads at zero are reported
sw = sm;
sw.model.random = struct('b_q', 'normal(0.3)', 'b_acc', 'normal(0.4)');
fs = dce_simulate(sw, rm.design, 'Respondents', 30, 'Replications', 30, 'Estimate', 'mxl', 'Draws', 200, 'Seed', 3, 'Verbose', 0);
nf = sum(cell2mat(struct2cell(fs.estimation.failures)));
T = add(T, 'simulate', 'Few respondents and weak heterogeneity: the share estimated, the reasons and the spreads at zero are reported', ...
    fs.successfulFits + nf == 30 && fs.converged == fs.successfulFits / 30 && all(fs.estimation.spreadAtZero.Share > 0.05) && ...
    any(contains(fs.notes, 'Spreads estimated at zero')) && any(contains(fs.notes, 'power is below 80%')) && ...
    all(sum(isnan(fs.estimation.estimates), 2) == 30 - fs.successfulFits), ...
    sprintf('%d of 30 estimated, at zero %.0f%% and %.0f%%', fs.successfulFits, 100 * fs.estimation.spreadAtZero.Share));
% the options through dce_cli
fm = fullfile(tmp, 'mxl.json');
fid = fopen(fm, 'w'); fprintf(fid, '%s', jsonencode(sm)); fclose(fid);
writetable(rm.design, fullfile(tmp, 'mxl_design.csv'));
txt = evalc(['sc = dce_cli(fm, fullfile(tmp, ''mxl''), ''Evaluate'', fullfile(tmp, ''mxl_design.csv''), ''Simulate'', true, ''Estimate'', ''mxl'', ' ...
    '''Respondents'', 150, ''Replications'', 3, ''Draws'', 100, ''StartValues'', ''mnl'', ''Cost'', ''b_cost'');']);
T = add(T, 'simulate', 'dce_cli passes Estimate, Draws and StartValues to the simulation, and DCE_RESULT says which model was estimated', ...
    contains(txt, '"estimated":"mxl"') && strcmp(sc.simulation.estimated, 'mxl') && numel(sc.simulation.parameters) == 6 && sc.simulation.estimation.draws == 100 && ...
    strcmp(sc.simulation.estimation.startValues, 'mnl') && numel(sc.simulation.wtp) == 2 && ...
    throws(@() dce_cli(fm, fullfile(tmp, 'mxl2'), 'Evaluate', fullfile(tmp, 'mxl_design.csv'), 'Estimate', 'mxl'), 'dce:options:value'), '');
if ~quick
    mc = dce_simulate(rm, 'Respondents', 300, 'Replications', 60, 'Estimate', 'mxl', 'Draws', 500, 'Seed', 4, 'Verbose', 0);
    rt = mc.parameters.EmpiricalSD ./ mc.parameters.PredictedSE;
    zb = abs(mc.parameters.MeanEstimate - mc.parameters.Truth) ./ (mc.parameters.EmpiricalSD / sqrt(60));
    T = add(T, 'monte carlo', 'Panel mixed logit estimated on 60 simulated surveys of 300 respondents: estimates centred, spread as the panel information predicts', ...
        mc.converged == 1 && all(rt > 0.7 & rt < 1.4) && all(zb < 4) && all(mc.parameters.Coverage > 0.85), sprintf('SD ratios %.2f-%.2f', min(rt), max(rt)));
end


% ======================= 11. update of a design after a pilot ====================================
% (checks of this feature go between this line and the next section)
% ---- correlated Bayesian priors: model.priorCovariance
plG = struct('name', 'wave1', 'alternatives', {{'a', 'b', 'sq'}}, 'rows', 24, 'blocks', 3);
plG.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
plG.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
plG.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
plU = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
plG.model.utility = struct('a', plU, 'b', plU, 'sq', 'asc_sq');
plG.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
plNames = {'b_q[1]', 'b_q[2]', 'b_acc', 'b_cost', 'asc_sq'};
plSd = [0.11 0.137 0.09 0.0041 0.21];
plR = [1 0.6 0.2 -0.3 0.1; 0.6 1 0.1 -0.2 0.3; 0.2 0.1 1 0.4 0; -0.3 -0.2 0.4 1 -0.5; 0.1 0.3 0 -0.5 1];
plV = plR .* (plSd' * plSd);
plC = plG;
plC.model.priorCovariance = struct('names', {plNames([4 1 5 2 3])}, 'matrix', plV([4 1 5 2 3], [4 1 5 2 3]));   % any order of the names
plO = dd_options(struct());
Cc = dd_compile(plC);
dc = dd_draws(Cc, 8192, 1, 3, plO.DrawType);
errV = max(abs(cov(dc.B') - plV) ./ (plSd' * plSd), [], 'all');
errM = max(abs(mean(dc.B, 2)' - [0.35 0.6 0.3 -0.03 0.2]) ./ plSd);
T = add(T, 'pilot', 'priorCovariance: the prior draws have the given covariance matrix, and the priors as their means', errV < 0.01 && errM < 0.005, ...
    sprintf('largest error of a covariance %.2g of the product of the standard deviations, of a mean %.2g standard deviations', errV, errM));
plI = plG;                                   % the same standard deviations as independent normal priors
plI.model.priors = struct('b_q', {{'N(0.35, 0.11)', 'N(0.6, 0.137)'}}, 'b_acc', 'N(0.3, 0.09)', 'b_cost', 'N(-0.03, 0.0041)', 'asc_sq', 'N(0.2, 0.21)');
plD = plG;
plD.model.priorCovariance = struct('names', {plNames}, 'matrix', diag(plSd.^2));
plOld = dce_design(plG, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BlockRestarts', 3);
di = dd_draws(dd_compile(plI), 256, 1, 3, plO.DrawType);
dd = dd_draws(dd_compile(plD), 256, 1, 3, plO.DrawType);
ei = dce_evaluate(plI, plOld, 'Verbose', 0);
ed = dce_evaluate(plD, plOld, 'Verbose', 0);
ec = dce_evaluate(plC, plOld, 'Verbose', 0);
T = add(T, 'pilot', 'A diagonal priorCovariance gives the draws and the D-error of independent normal priors, bit for bit; a specification without the field has no correlated prior', ...
    isequal(di.B, dd.B) && isequal(ei.models.Derror, ed.models.Derror) && isequal(ei.models.bayes, ed.models.bayes) && isempty(dd_compile(plG).model.pcov) && ...
    ec.models.Derror ~= ei.models.Derror && ec.models.DerrorFixed == ei.models.DerrorFixed, sprintf('D-error %.6f, with the correlations %.6f', ed.models.Derror, ec.models.Derror));
ckc = dce_check(plC);
T = add(T, 'pilot', 'dce_check shows the standard deviations of a correlated prior and says that it is correlated', ...
    strcmp(ckc.models{1}.coefficients.Prior{4}, 'N(-0.03, 0.0041)') && contains(ckc.models{1}.reading{4}, 'correlated with the priors of other parameters') && ...
    max(abs(ckc.models{1}.priorCorrelation.matrix - plR), [], 'all') < 1e-12, '');
plBad = {struct('names', {plNames}, 'matrix', plV + triu(ones(5), 1) * 1e-4), ...                  % not symmetric
    struct('names', {plNames}, 'matrix', (plR + 2 * (1 - eye(5))) .* (plSd' * plSd)), ...          % correlations above 1
    struct('names', {[plNames(1:4) {'b_nothing'}]}, 'matrix', plV), ...                             % unknown name
    struct('names', {plNames(1:4)}, 'matrix', plV), ...                                             % four names, five rows
    struct('names', {{'b_q', 'b_acc'}}, 'matrix', eye(2)), ...                                      % a coded parameter has one coefficient per level
    struct('names', {plNames}, 'matrix', plV - diag([0 0 0 0 1])), ...                              % negative variance
    struct('names', {plNames})};                                                                    % no matrix
okB = true;
for i = 1:numel(plBad)
    okB = okB && throws(@() dce_check(setfield(plG, 'model', setfield(plG.model, 'priorCovariance', plBad{i}))), 'dce:spec:priorCovariance'); %#ok<SFLD>
end
okB = okB && throws(@() dce_check(setfield(plI, 'model', setfield(plI.model, 'priorCovariance', struct('names', {plNames}, 'matrix', plV)))), 'dce:spec:priorCovariance'); %#ok<SFLD>
T = add(T, 'pilot', 'priorCovariance: a matrix that is not symmetric or not positive semidefinite, unknown names, a wrong size and a second prior distribution are errors', okB, '');
[plQ, plE] = eig(plR);
plE(1, 1) = -1e-8;                           % indefinite by a rounding error
plRn = plQ * plE * plQ';
plRn = plRn ./ (sqrt(diag(plRn)) * sqrt(diag(plRn))');
plN = plG;
plN.model.priorCovariance = struct('names', {plNames}, 'matrix', ((plRn + plRn') / 2) .* (plSd' * plSd));
Cn = dd_compile(plN);
dn = dd_draws(Cn, 8192, 1, 3, plO.DrawType);
T = add(T, 'pilot', 'A covariance matrix that is indefinite by a rounding error is replaced by a valid one next to it (negative eigenvalues of the correlations set to zero), with a note; the variances stay', ...
    any(contains(Cn.notes, 'was not positive semidefinite, by a rounding error')) && max(abs(Cn.model.pcov.sd - plSd) ./ plSd) < 1e-12 && ...
    max(abs(cov(dn.B') - plN.model.priorCovariance.matrix) ./ (plSd' * plSd), [], 'all') < 0.01, '');
% a mixed logit: the spread of a random coefficient in the correlated prior; the multinomial-logit surrogate keeps the means
plX = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'blocks', 3, 'dominance', false);
plX.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
plVx = [0.0225 0.003 -0.004; 0.003 0.0064 0.002; -0.004 0.002 0.01];        % bx, bp, sd(bx)
plX.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), 'priors', struct('bx', 0.5, 'bp', -0.4), ...
    'random', struct('bx', 'normal(0.4)'), 'priorCovariance', struct('names', {{'sd(bx)', 'bp', 'bx'}}, 'matrix', plVx([3 2 1], [3 2 1])));
Cx = dd_compile(plX);
dx = dd_draws(Cx, 4096, 4, 3, plO.DrawType);
sx = sqrt(diag(plVx));
Cm = dd_searchmodel(Cx, setfield(plO, 'PanelSurrogate', 'mnl')); %#ok<SFLD>
dm = dd_draws(Cm, 4096, 4, 3, plO.DrawType);
plXd = [0 1 1 2; 1 3 2 1; 2 2 0 3; 0 3 2 2; 1 1 0 2; 2 3 1 1; 0 2 1 3; 1 2 2 3; 2 1 0 1; 0 1 2 3; 1 3 0 2; 2 2 1 1];
ex = dce_evaluate(plX, plXd, 'Blocks', repelem((1:3)', 4), 'Verbose', 0);
T = add(T, 'pilot', 'priorCovariance over means and a spread (sd(name)) of a panel mixed logit; the multinomial-logit surrogate keeps the block of the means', ...
    max(abs(cov([dx.B; dx.Sg]') - plVx) ./ (sx * sx'), [], 'all') < 0.02 && isequal(Cm.model.pcov.names, {'bx', 'bp'}) && ...
    max(abs(cov(dm.B') - plVx(1:2, 1:2)) ./ (sx(1:2) * sx(1:2)'), [], 'all') < 0.02 && isfinite(ex.models.Derror) && ex.models.bayes.draws == 16, ...
    sprintf('Bayesian D-error %.4f', ex.models.Derror));

% ---- dce_update: priors from the estimates of a pilot, old design against new design
plEst = struct('names', {{'Quality medium', 'Quality high', 'b_acc', 'minus cost in tens', 'ASC_SQ'}}, 'estimates', [0.15 1.05 0.55 0.5 -0.25], ...
    'covariance', plV .* ([1 1 1 -10 1]' * [1 1 1 -10 1]), 'source', 'self-test');
plMap = {'b_q[1]', 'Quality medium', 1; 'b_q[2]', 'Quality high', 1; 'b_cost', 'minus cost in tens', -0.1};
up = dce_update(plG, plEst, plOld, 'Map', plMap, 'Restarts', 2, 'Kicks', 2, 'BlockRestarts', 3, 'Verbose', 0);
upM = up.spec.model;
T = add(T, 'pilot', 'dce_update: estimates matched to the coefficients by name (also without regard to case) and by a map with a scale; the specification holds them with their covariance', ...
    isequal(upM.priors.b_q, [0.15 1.05]) && abs(upM.priors.b_cost + 0.05) < 1e-15 && upM.priors.asc_sq == -0.25 && isequal(upM.priorCovariance.names, plNames) && ...
    max(abs(upM.priorCovariance.matrix - plV), [], 'all') < 1e-15 && isequal(up.coefficients.EstimateName', plEst.names) && up.correlated && strcmp(up.priors, 'bayesian'), '');
reOld = dce_evaluate(up.spec, plOld.design, 'Verbose', 0);
cu = up.comparison;
T = add(T, 'pilot', 'dce_update: the old design is evaluated under the new priors, and the new design is no worse', ...
    isequal(up.old.models.Derror, reOld.models.Derror) && up.new.objective <= up.old.objective && up.startUsed && up.new.checks.constraintsOK && ...
    cu.DerrorOld == up.old.models.Derror && cu.DerrorNew == up.new.models.Derror && cu.respondentsNew == up.new.sampleSize.respondents, ...
    sprintf('D-error %.5f -> %.5f%s', up.old.models.Derror, up.new.models.Derror, ternary(up.kept, ' (old cards kept)', '')));
T = add(T, 'pilot', 'dce_update: the comparison over the prior draws uses the draws of the reported values (their mean is the Bayesian D-error)', ...
    cu.draws.n == 2048 && abs(cu.draws.DerrorMeanOld / up.old.models.Derror - 1) < 1e-12 && abs(cu.draws.DerrorMeanNew / up.new.models.Derror - 1) < 1e-12 && ...
    cu.draws.shareNewBetter >= 0 && cu.draws.shareNewBetter <= 1 && (up.kept || cu.draws.DerrorMeanNew < cu.draws.DerrorMeanOld) && cu.draws.ratioQ05 <= cu.draws.ratioMedian, ...
    sprintf('new design better in %.0f%% of the draws, median ratio %.3f', 100 * cu.draws.shareNewBetter, cu.draws.ratioMedian));
upJ = jsondecode(jsonencode(up.spec));
T = add(T, 'pilot', 'dce_update: the updated specification survives JSON unchanged', ...
    strcmp(dd_spechash(upJ), dd_spechash(jsondecode(jsonencode(upJ)))) && isequal(dce_evaluate(upJ, plOld.design, 'Verbose', 0).models.Derror, reOld.models.Derror), '');
% fixed priors, standard errors only, a table, inline priors, partial updates
plT = table({'b_q_1'; 'B_Q_2'; 'b_acc'; 'b_cost'; 'asc_sq'}, [0.15; 1.05; 0.55; -0.05; -0.25], plSd', 'VariableNames', {'Parameter', 'Estimate', 'Std. err.'});
plGi = plG;
plGi.model.utility.a = strrep(plU, 'b_cost', 'b_cost[-0.03]');
plGi.model.priors = rmfield(plGi.model.priors, 'b_cost');
uf = dce_update(plGi, plT, plOld, 'Priors', 'fixed', 'Restarts', 2, 'Kicks', 2, 'BlockRestarts', 3, 'Verbose', 0);
ui = dce_update(plGi, plT, plOld, 'SEMultiplier', 2, 'Search', false, 'Verbose', 0);
upp = dce_update(plG, struct('names', {{'b_q[1]', 'b_q[2]', 'b_cost', 'zzz'}}, 'estimates', [0.4 0.7 -0.03 9], 'se', [0.1 0.1 0.01 NaN]), plOld, 'Partial', true, 'Search', false, 'Verbose', 0);
T = add(T, 'pilot', 'dce_update with fixed priors: numbers in the specification, no inline prior left, and still a comparison over draws of the estimates', ...
    isequal(uf.spec.model.priors.b_q, [0.15 1.05]) && uf.spec.model.priors.b_cost == -0.05 && ~contains(uf.spec.model.utility.a, '[') && ~isfield(uf.spec.model, 'priorCovariance') && ...
    isempty(uf.old.models.bayes) && uf.comparison.draws.n == 2048 && uf.new.objective <= uf.old.objective, sprintf('D-error %.5f -> %.5f', uf.old.models.Derror, uf.new.models.Derror));
T = add(T, 'pilot', 'dce_update with standard errors only: independent normal priors, wider by SEMultiplier; Partial keeps the priors of coefficients without an estimate', ...
    isequal(ui.spec.model.priors.b_q, {'N(0.15, 0.22)', 'N(1.05, 0.274)'}) && strcmp(ui.spec.model.priors.b_cost, 'N(-0.05, 0.0082)') && isempty(ui.new) && ~ui.correlated && ...
    upp.spec.model.priors.b_acc == 0.3 && upp.spec.model.priors.asc_sq == 0.2 && strcmp(upp.spec.model.priors.b_cost, 'N(-0.03, 0.01)') && any(contains(upp.notes, 'no estimate for b_acc, asc_sq')) && any(contains(upp.notes, 'zzz')), '');
% several models: the estimates of a multinomial logit as the means of the multinomial logit and of the mixed logit
plM2 = rmfield(plX, 'model');
plM2.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', plX.model.utility, 'priors', plX.model.priors), ...
    setfield(rmfield(plX.model, 'priorCovariance'), 'name', 'MXL')}; %#ok<SFLD>
plE2 = struct('names', {{'bx', 'bp'}}, 'estimates', [0.62 -0.36], 'se', [0.1 0.05]);
u2 = dce_update(plM2, plE2, plXd, 'Blocks', repelem((1:3)', 4), 'Model', {'MNL', 'MXL'}, 'Search', false, 'Verbose', 0);
u1 = dce_update(plM2, plE2, plXd, 'Blocks', repelem((1:3)', 4), 'Search', false, 'Verbose', 0);
T = add(T, 'pilot', 'dce_update with several models: the estimates become the priors of the models named in Model (by default of the first); spreads without an estimate are kept, with a note', ...
    strcmp(u2.spec.models{1}.priors.bx, 'N(0.62, 0.1)') && strcmp(u2.spec.models{2}.priors.bp, 'N(-0.36, 0.05)') && strcmp(u2.spec.models{2}.random.bx, 'normal(0.4)') && ...
    numel(u2.comparison) == 2 && height(u2.coefficients) == 5 && any(contains(u2.notes, 'no spread for sd(bx)')) && isequal(u2.models, {'MNL', 'MXL'}) && ...
    u2.comparison(2).draws.n == 16 && strcmp(u1.spec.models{1}.priors.bp, 'N(-0.36, 0.05)') && u1.spec.models{2}.priors.bx == 0.5 && ~u1.comparison(2).updated, '');
% the old cards are kept when nothing better exists, and are no start when they break the constraints under the new priors
plS = struct('alternatives', {{'a', 'b'}}, 'rows', 4);
plS.attributes = struct('x', [0 1], 'p', [1 2 3 4]);
plS.model.utility = struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p');
plS.model.priors = struct('bx', 0.8, 'bp', -0.5);
plBest = dce_design(plS, 'Verbose', 0, 'Method', 'exhaustive');
uk = dce_update(plS, struct('names', {{'bx', 'bp'}}, 'estimates', [0.8 -0.5]), plBest, 'Verbose', 0, 'Restarts', 2, 'Kicks', 2);
ux = dce_update(plS, struct('names', {{'bx', 'bp'}}, 'estimates', [-0.8 -0.5]), plBest, 'Verbose', 0, 'Restarts', 2, 'Kicks', 2);
T = add(T, 'pilot', 'dce_update keeps the old cards when the search finds nothing better, and does not start from cards that break the constraints under the new priors', ...
    uk.kept && isequal(uk.new.levels, plBest.levels) && ~isempty(uk.searched) && strcmp(uk.priors, 'fixed') && ...
    ~ux.startUsed && ~ux.kept && ~ux.old.checks.constraintsOK && ux.new.checks.constraintsOK && any(contains(ux.notes, 'does not satisfy the specification')), '');
% errors
plE5 = @(b, extra) struct('names', {[plNames extra]}, 'estimates', [b 9 * ones(1, numel(extra))], 'se', [plSd ones(1, numel(extra))]);
plB = [0.4 0.7 0.2 -0.03 0.3];
okE = throws(@() dce_update(plG, plEst, plOld, 'Verbose', 0, 'Map', plMap(1:2, :)), 'dce:update:missing') && ...
    throws(@() dce_update(plG, plE5(plB, {'b_other'}), [], 'Verbose', 0), 'dce:update:unknown') && ...
    throws(@() dce_update(plG, plE5([0.4 0.7 0.2 -3 0.3], {}), [], 'Verbose', 0), 'dce:update:unit') && ...
    throws(@() dce_update(plG, struct('names', {plNames}, 'estimates', plB), [], 'Priors', 'bayesian', 'Verbose', 0), 'dce:update:se') && ...
    throws(@() dce_update(plG, struct('names', {plNames}, 'estimates', plB(1:4)), [], 'Verbose', 0), 'dce:update:estimates') && ...
    throws(@() dce_update(plG, fullfile(tmp, 'no_estimates.json'), [], 'Verbose', 0), 'dce:update:estimates') && ...
    throws(@() dce_update(plG, struct('names', {plNames}, 'estimates', plB, 'covariance', (plR + 2 * (1 - eye(5))) .* (plSd' * plSd)), [], 'Verbose', 0), 'dce:update:estimates') && ...
    throws(@() dce_update(plG, plE5(plB, {}), [], 'Model', 'MXL', 'Verbose', 0), 'dce:update:model') && ...
    throws(@() dce_update(plG, plE5(plB, {}), [], 'Map', {'b_nothing', 'asc_sq'}, 'Verbose', 0), 'dce:update:map') && ...
    throws(@() dce_update(setfield(plG, 'type', 'orthogonal'), plE5(plB, {}), [], 'Verbose', 0), 'dce:update:type') && ...
    throws(@() dce_update(plG, plE5(plB, {}), [], 'Restartz', 3, 'Verbose', 0), 'dce:options:unknown'); %#ok<SFLD>
T = add(T, 'pilot', 'dce_update: missing and unknown names, an estimate in an impossible unit, Bayesian priors without standard errors, unreadable estimates, an unknown model and a bad map are errors', okE, '');
% a result of the estimation package DCE: multinomial logit, and mixed logit with uncorrelated coefficients
plRes = struct('bhat', [0.15 1.05 0.55 0.5 -0.25]', 'ihess', plEst.covariance, 'std', sqrt(diag(plEst.covariance)), ...
    'EstimOpt', struct('NVarA', 5, 'NamesA', {plEst.names'}, 'WTP_space', 0, 'NVarM', 0, 'NVarS', 0, 'NVarNLT', 0, 'NP', 120));
ur = dce_update(plG, struct('MNL0', struct('bhat', 1, 'EstimOpt', struct()), 'MNL', plRes), plOld, 'Map', plMap, 'Search', false, 'Verbose', 0);
plResW = plRes;
plResW.EstimOpt.WTP_space = 1;
plXs = rmfield(plX, 'model');
plXs.model = rmfield(plX.model, 'priorCovariance');
plMx = struct('bhat', [0.62 0.36 -0.5 0]', 'ihess', diag([0.1 0.02 0.12 1].^2), 'EstimOpt', struct('NVarA', 2, 'NamesA', {{'x'; 'minus price'}}, 'Dist', [0; -1], 'FullCov', 0));
um = dce_update(plXs, plMx, [], 'Map', {'bx', 'x', 1; 'bp', 'minus price', -1; 'sd(bx)', 'sd(x)', 1}, 'Search', false, 'Verbose', 0);
T = add(T, 'pilot', 'dce_update reads results of the package DCE (MNL; MXL with uncorrelated coefficients: a negative standard deviation is its absolute value); WTP space is an error', ...
    isequal(ur.spec.model.priors, up.spec.model.priors) && max(abs(ur.spec.model.priorCovariance.matrix - plV), [], 'all') < 1e-15 && ur.estimates.respondents == 120 && ...
    throws(@() dce_update(plG, plResW, [], 'Map', plMap, 'Verbose', 0), 'dce:update:results') && ...
    um.spec.model.priors.bx == 0.62 && um.spec.model.priors.bp == -0.36 && strcmp(um.spec.model.random.bx, 'normal(0.5)') && ...
    isequal(um.spec.model.priorCovariance.names, {'bx', 'bp', 'sd(bx)'}) && max(abs(diag(um.spec.model.priorCovariance.matrix)' - [0.1 0.02 0.12].^2)) < 1e-15, '');
% files and the command line
plEst.map = struct('coefficient', {'b_q[1]', 'b_q[2]', 'b_cost'}, 'estimate', {'Quality medium', 'Quality high', 'minus cost in tens'}, 'scale', {1, 1, -0.1});
fid = fopen(fullfile(tmp, 'pilot_estimates.json'), 'w'); fprintf(fid, '%s', jsonencode(plEst)); fclose(fid);
fid = fopen(fullfile(tmp, 'pilot_spec.json'), 'w'); fprintf(fid, '%s', jsonencode(plG)); fclose(fid);
writetable(plOld.design, fullfile(tmp, 'pilot_design.csv'));
txt = evalc('su = dce_cli(fullfile(tmp, ''pilot_spec.json''), fullfile(tmp, ''update''), ''Update'', fullfile(tmp, ''pilot_estimates.json''), ''Start'', fullfile(tmp, ''pilot_design.csv''), ''Restarts'', 2, ''Kicks'', 2, ''BlockRestarts'', 3);');
lines = splitlines(strtrim(txt));
ju = jsondecode(extractAfter(char(lines(end)), 'DCE_RESULT '));
T = add(T, 'pilot', 'dce_cli with Update and Start: the same design as dce_update, the comparison in DCE_RESULT, the updated specification and the summary as files', ...
    ju.ok && isequal(readmatrix(su.files.design), up.new.design{:, :}) && abs(ju.update.comparison.DerrorOld - up.old.models.Derror) < 1e-12 && ...
    abs(ju.update.comparison.draws.shareNewBetter - cu.draws.shareNewBetter) < 1e-12 && numel(ju.update.coefficients) == 5 && islogical(ju.update.oldDesignKept) && ...
    isfile(su.files.spec) && isfile(su.files.update) && strcmp(dce_check(su.files.spec).specHash, dd_spechash(up.spec)) && ...
    contains(fileread(su.files.update), 'old design') && startsWith(lines{1}, 'Updated specification saved to: ') && startsWith(lines{end - 1}, 'Results saved to: '), '');
fclose(fopen(fullfile(tmp, 'update', 'second_spec.json'), 'w'));
plF = {fullfile(tmp, 'pilot_spec.json'), fullfile(tmp, 'pilot_estimates.json'), fullfile(tmp, 'update')};
txt = evalc(['e1 = throws(@() dce_cli(plF{1}, plF{3}, ''Name'', ''first'', ''Priors'', ''fixed''), ''dce:options:value''); ' ...
    'e2 = throws(@() dce_cli(plF{1}, plF{3}, ''Name'', ''second'', ''Update'', plF{2}), ''dce:export:exists''); ' ...
    'e3 = throws(@() dce_cli(plF{1}, plF{3}, ''Name'', ''third'', ''Update'', plF{2}, ''Start'', fullfile(tmp, ''no.csv'')), ''dce:design:file'');']); %#ok<NASGU>
T = add(T, 'pilot', 'dce_cli: an option of the update without Update, an existing file of an earlier update and an old design that is not there are errors', e1 && e2 && e3, '');


% ======================= 12. speed of the search =================================================
% (checks of this feature go between this line and the next section)
% The search has quick paths for what it does most often (dd_fastplan). A quick path must return
% the numbers of the general function bit for bit: a last digit that differs can change the order
% of two moves and with it the design. Checked here on every computer, for seven specifications:
% fixed priors, Bayesian priors (mean and median), a parameter out of the criterion (nuisance,
% known), dominance against a fixed alternative with a zero prior, and three designed alternatives.
nZ = 8;
okZ = true(nZ, 7);
for iz = 1:7
    spZ = speedSpec(iz);
    CZ = dd_compile(spZ);
    oZ = dd_options(CZ.spec, 'Verbose', 0, 'BayesDraws', 16, 'Restarts', 1, 'Kicks', 0);
    CsZ = dd_searchmodel(CZ, oZ);
    [DRZ, CsZ] = dd_draws(CsZ, oZ.BayesDraws, oZ.RandomDraws, oZ.Seed, oZ.DrawType, 0);
    CfZ = dd_fastplan(CsZ, DRZ, true);
    MZ = CsZ.model(1);
    KZ = CfZ.fast.crit{1};
    rsZ = RandStream('mt19937ar', 'Seed', 100 + iz);
    NZ = 400;
    DZ = zeros(NZ, CZ.K);
    for k = 1:CZ.K
        DZ(:, k) = randi(rsZ, CZ.L(k), NZ, 1);
    end
    % feasibility of tasks: the tables of dd_domtab against the comparison of utilities
    [ok1Z, why1Z] = dd_rowok(CZ, DZ);
    [ok2Z, why2Z] = refRowok(CZ, DZ);
    okZ(1, iz) = isequal(ok1Z, ok2Z) && isequal(why1Z, why2Z) && isequal(dd_rowok(CZ, DZ(1:3, :)), ok2Z(1:3)) && isequal(dd_rowok(CZ, DZ(5, :)), ok2Z(5));
    % repeated tasks: hash values against the comparison of the tasks
    for q = 1:40
        DdZ = DZ(randperm(rsZ, NZ, CZ.S), :);
        if mod(q, 2) == 0
            DdZ(randi(rsZ, CZ.S), :) = DdZ(randi(rsZ, CZ.S), :);
        end
        if mod(q, 3) == 0 && ~isempty(CZ.mirrorPairs)
            aZ = randi(rsZ, CZ.S);
            bZ = randi(rsZ, CZ.S);
            DdZ(aZ, :) = DdZ(bZ, :);
            DdZ(aZ, [CZ.mirrorPairs(1).ka CZ.mirrorPairs(1).kb]) = DdZ(bZ, [CZ.mirrorPairs(1).kb CZ.mirrorPairs(1).ka]);
        end
        okZ(2, iz) = okZ(2, iz) && isequal(dd_dups(CZ, DdZ), refDups(CZ, DdZ));
    end
    % coded regressors: all terms at once against one by one
    XZ = dd_X(MZ, DZ);
    okZ(3, iz) = isequal(XZ, refX(MZ, DZ)) && isequal(dd_X(MZ, DZ(7, :)), refX(MZ, DZ(7, :)));
    % the table of all tasks against the information of sets of tasks
    IZ = dd_rowinfo(MZ, XZ, DRZ(1));
    if ~isempty(CfZ.fast.tab)
        idZ = (DZ - 1) * CfZ.fast.tab.stride + 1;
        okZ(4, iz) = isequal(CfZ.fast.tab.I{1}(:, :, idZ, :), IZ) && isequal(CfZ.fast.tab.ok(idZ), ok1Z);
        for q = 1:20
            subZ = randperm(rsZ, NZ, 1 + randi(rsZ, 30));
            okZ(4, iz) = okZ(4, iz) && isequal(CfZ.fast.tab.I{1}(:, :, idZ(subZ), :), dd_rowinfo(MZ, dd_X(MZ, DZ(subZ, :)), DRZ(1)));
        end
    else
        okZ(4, iz) = iz == 7;           % only the specification with three designed alternatives is too large for a table
    end
    % D-error and its gradient: sums of the tasks of random designs (every tenth is one task, which identifies nothing)
    nP = 60;
    AZ = zeros(size(IZ, 1), size(IZ, 2), nP, size(IZ, 4));
    for q = 1:nP
        AZ(:, :, q, :) = sum(IZ(:, :, randperm(rsZ, NZ, CZ.S - (CZ.S - 1) * (mod(q, 10) == 0)), :), 3);
    end
    [f1Z, fr1Z] = dd_crit(AZ, MZ, 'd');
    [f2Z, fr2Z] = dd_dfast(AZ, KZ);
    okZ(5, iz) = isequal(f1Z, f2Z) && isequal(fr1Z, fr2Z) && any(isinf(f1Z)) && any(isfinite(f1Z));
    for q = 1:nP
        [fqZ, frqZ] = dd_dfast(AZ(:, :, q, :), KZ);
        okZ(5, iz) = okZ(5, iz) && isequal(dd_crit(AZ(:, :, q, :), MZ, 'd'), fqZ);
        if size(AZ, 4) == 1                  % one prior draw: a design alone gives the value it has in a batch
            okZ(5, iz) = okZ(5, iz) && fqZ == f2Z(q);
        end
        if KZ.grad
            GqZ = dd_critgrad(AZ(:, :, q, :), MZ, 'd');
            okZ(6, iz) = okZ(6, iz) && isequal(GqZ, dd_dgrad(AZ(:, :, q, :), KZ)) && isequal(GqZ, dd_dgrad(AZ(:, :, q, :), KZ, frqZ));
        end
    end
    % the local search with the quick paths and without them: the same moves from the same start
    CpZ = CfZ;
    CpZ.fast.crit = cell(1, CsZ.M);
    CpZ.fast.tab = [];
    D0Z = dd_initial(CsZ, RandStream('mrg32k3a', 'Seed', 3));
    [DaZ, faZ, saZ] = dd_localsearch(CfZ, D0Z, DRZ, oZ, RandStream('mrg32k3a', 'Seed', 5));
    [DbZ, fbZ, sbZ] = dd_localsearch(CpZ, D0Z, DRZ, oZ, RandStream('mrg32k3a', 'Seed', 5));
    okZ(7, iz) = isequal(DaZ, DbZ) && faZ == fbZ && isequal(saZ, sbZ) && saZ.moves > 0;
end
namesZ = {'fixed', 'Bayesian', 'median', 'nuisance', 'known', 'fixed alternative', 'three alternatives'};
failZ = @(r) strjoin(namesZ(~okZ(r, :)), ', ');
T = add(T, 'speed', 'Feasibility of tasks from the tables of level pairs = comparison of the utilities', all(okZ(1, :)), failZ(1));
T = add(T, 'speed', 'Repeated tasks by hash values = comparison of the tasks themselves', all(okZ(2, :)), failZ(2));
T = add(T, 'speed', 'Coded regressors filled in at once = term by term', all(okZ(3, :)), failZ(3));
T = add(T, 'speed', 'Table of all tasks = information and feasibility of any set of tasks, bit for bit', all(okZ(4, :)), failZ(4));
T = add(T, 'speed', 'Quick D-error = dd_crit bit for bit (batches, single designs, designs that do not identify the model)', all(okZ(5, :)), failZ(5));
T = add(T, 'speed', 'Quick gradient of the D-error = dd_critgrad bit for bit', all(okZ(6, :)), failZ(6));
T = add(T, 'speed', 'Local search with and without the quick paths: same design, objective and evaluated moves', all(okZ(7, :)), failZ(7));
% Fixed searches, so that a change of the inner loop cannot alter designs unnoticed. Pinned are the
% results of version 0.5.0 before the quick paths: the checksum of the sorted level matrix, the
% number of evaluated moves and the objective. A search follows the last digit of sums, so another
% processor or numerical library can lead it to another design of the same quality. The check
% therefore passes in three ways and says which: the pinned search bit for bit; another path to the
% pinned objective (within 1e-9); or another design that is at most 1% worse. In the last two cases
% the detail says that the search differs. On the computer on which a change of the search is
% developed that text means that the change alters designs (compare with tests/bench_speed.m).
pinZ = {1, 'swap',  {'Restarts', 3, 'Kicks', 12},                 '3a2e3613', 899,  0.14472930969
        2, 'swap',  {'Restarts', 2, 'Kicks', 4, 'BayesDraws', 16}, '9ff88c2f', 357,  0.146622119839
        8, 'both',  {'Restarts', 2, 'Kicks', 6},                  'bcb22bed', 1059, 0.141319806757
        7, 'swap',  {'Restarts', 1, 'Kicks', 4},                  '40f9c6ac', 682,  0.0255553554006};
gotZ = cell(size(pinZ, 1), 1);
okPin = true;
for iz = 1:size(pinZ, 1)
    CZ = dd_compile(speedSpec(pinZ{iz, 1}));
    oZ = dd_options(CZ.spec, 'Verbose', 0, 'Seed', 1, pinZ{iz, 3}{:});
    oZ.method = pinZ{iz, 2};
    CsZ = dd_searchmodel(CZ, oZ);
    [DRZ, CsZ] = dd_draws(CsZ, oZ.BayesDraws, oZ.RandomDraws, oZ.Seed, oZ.DrawType, 0);
    poolZ = [];
    if strcmp(oZ.method, 'both')
        poolZ = dd_candidates(CsZ, DRZ, oZ);
    end
    [candZ, logZ] = dd_search(CsZ, DRZ, oZ, [], [], poolZ);
    [okZ1, gotZ{iz}] = pinnedSearch(levelSum(sortrows(candZ(1).D)), sum([logZ.evaluations]), candZ(1).f, pinZ{iz, 4}, pinZ{iz, 5}, pinZ{iz, 6});
    okPin = okPin && okZ1;
end
T = add(T, 'speed', 'Four fixed searches return the designs of version 0.5.0, or designs as good (fixed and Bayesian priors, whole tasks replaced, no table of tasks)', okPin, strjoin(gotZ, ', '));
% the three ways to pass, and the one to fail, with made-up results (on the reference computer only the first way is ever taken)
[p1Z, t1Z] = pinnedSearch('ffffffff', 2, 0.1, 'ffffffff', 2, 0.1);
[p2Z, t2Z] = pinnedSearch('00000000', 1, 0.1 * (1 + 5e-10), 'ffffffff', 2, 0.1);
[p3Z, t3Z] = pinnedSearch('00000000', 1, 0.1005, 'ffffffff', 2, 0.1);
[p4Z, t4Z] = pinnedSearch('00000000', 1, 0.102, 'ffffffff', 2, 0.1);
T = add(T, 'speed', 'Comparison with a pinned search: another path to its objective and a design at most 1% worse pass with a remark, a worse design fails', ...
    p1Z && strcmp(t1Z, 'ffffffff 2') && p2Z && contains(t2Z, 'but its objective') && contains(t2Z, 'another processor') && ...
    p3Z && contains(t3Z, 'differs from the pinned one') && contains(t3Z, 'another processor') && ~p4Z && contains(t4Z, 'is worse'), '');

% Row keys. The search recognises a repeated task by its key, D * C.hashW. Until 0.6.0 the
% key was a hash value that two different tasks shared about once in ten million pairs, so the search
% took some moves for repeats and left them out. The keys are exact now (dd_rowkeys). The pair of tasks
% below is the one that the Python port of the search found in a specification with 15 columns.
spK = speedSpec(9);
CK = dd_compile(spK);
oK = dd_options(CK.spec, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0);
CsK = dd_searchmodel(CK, oK);
[DRK, CsK] = dd_draws(CsK, oK.BayesDraws, oK.RandomDraws, oK.Seed, oK.DrawType, 0);
taskA = [3 2 1 3 6 3 2 1 2 5 1 3 2 1 1];
taskB = [1 1 2 3 3 2 2 2 3 6 4 3 1 1 1];
wOld = randi(RandStream('mt19937ar', 'Seed', 12345), 2^20, CK.K, 1);       % the weights of the hash until 0.6.0
rsK = RandStream('mt19937ar', 'Seed', 5);
okK = taskA * wOld == taskB * wOld && taskA * CK.hashW ~= taskB * CK.hashW && isreal(CK.hashW) && all(dd_rowok(CK, [taskA; taskB]));
nK = [0 0 0];
LK = {CK.L(:), 4 * ones(28, 1), 4 * ones(60, 1)};        % one number, two numbers (a complex key), more than two (hash values)
for iz = 1:3
    [wK, exK] = dd_rowkeys(LK{iz});
    DK = zeros(20000, numel(wK));
    for k = 1:numel(wK)
        DK(:, k) = randi(rsK, LK{iz}(k), 20000, 1);
    end
    DK = unique(DK, 'rows');
    hK = DK * wK;
    nK(iz) = size(DK, 1) - size(unique([real(hK) imag(hK)], 'rows'), 1);
    pmK = [numel(wK) / 2 + 1:numel(wK), 1:floor(numel(wK) / 2)];
    if iz > 1
        okK = okK && ~isreal(wK) && exK == (iz == 2) && isequal(DK(:, pmK) * wK, DK * wK(pmK)) && ...
            isequal(dd_iskey(hK(1:300), hK(200:400)), (1:300)' >= 200) && ~any(dd_iskey(hK(1:50), [hK(60:70); NaN]));
        % repeated and mirrored tasks through such keys
        CfK = struct('unique', true, 'mirror', true, 'mirrorPairs', struct('ka', 1:numel(wK) / 2, 'kb', numel(wK) / 2 + 1:numel(wK)), 'hashW', wK, 'mirrorW', wK(pmK));
        DdK = DK(1:30, :);
        DdK(7, :) = DdK(3, :);
        DdK(12, :) = DdK(5, pmK);
        okK = okK && isequal(dd_dups(CfK, DdK), refDups(CfK, DdK)) && nnz(dd_dups(CfK, DdK)) == 2;
    end
end
T = add(T, 'speed', 'Row keys are exact: two different tasks never share one (also the pair that shared a hash value until 0.6.0, and keys of two numbers)', ...
    okK && all(nK == 0), sprintf('%d, %d, %d pairs with the same key among 20000 random tasks', nK));
% the collision in a search: the design holds task B, and task A is the only candidate for a replacement
spK.balance = 'none';
CbK = dd_compile(spK);
CsbK = dd_searchmodel(CbK, oK);
[DRbK, CsbK] = dd_draws(CsbK, oK.BayesDraws, oK.RandomDraws, oK.Seed, oK.DrawType, 0);
DbK = dd_initial(CsbK, RandStream('mrg32k3a', 'Seed', 11));
DbK(1, :) = taskB;
MK = CsbK.model(1);
candK = struct('D', taskA, 'all', false, 'hash', taskA * CsbK.hashW, 'X', {{dd_X(MK, taskA)}}, 'I', {{dd_rowinfo(MK, dd_X(MK, taskA), DRbK(1))}}, 'rsub', {{1}}, 'full', true);
[D1K, ~, s1K] = dd_rowexchange(CsbK, DbK, DRbK, oK, RandStream('mrg32k3a', 'Seed', 2), candK);
ColdK = CsbK;                           % the same search with the hash of 0.6.0
ColdK.hashW = wOld;
for iz = 1:numel(ColdK.mirrorPairs)
    pmK = 1:ColdK.K;
    pmK([ColdK.mirrorPairs(iz).ka ColdK.mirrorPairs(iz).kb]) = [ColdK.mirrorPairs(iz).kb ColdK.mirrorPairs(iz).ka];
    ColdK.mirrorW(:, iz) = wOld(pmK);
end
candK.hash = taskA * wOld;
[~, ~, s0K] = dd_rowexchange(ColdK, DbK, DRbK, oK, RandStream('mrg32k3a', 'Seed', 2), candK);
T = add(T, 'speed', 'A task whose old hash value is that of a row of the design is not taken for a repeat: the row exchange uses it (with the hash of 0.6.0 it was hidden)', ...
    ~any(dd_dups(CsbK, DbK)) && ~ismember(taskA, DbK, 'rows') && s1K.moves == 1 && ismember(taskA, D1K, 'rows') && s0K.moves == 0, ...
    sprintf('%d move with exact keys, %d with the old hash', s1K.moves, s0K.moves));
% the local search of the case in which the collision was found (start of dd_initial, 60 rows): with the old
% hash 13 swaps of one column were left out and the search went another way. Like the pinned searches, the
% numbers can differ on another processor or numerical library; then the objectives must be close.
D0K = dd_initial(CsK, RandStream('mt19937ar', 'Seed', 21));
[~, f1K, s1K] = dd_localsearch(CsK, D0K, DRK, oK, RandStream('mt19937ar', 'Seed', 1402));
ColdK = CsK;
ColdK.hashW = wOld;
for iz = 1:numel(ColdK.mirrorPairs)
    pmK = 1:ColdK.K;
    pmK([ColdK.mirrorPairs(iz).ka ColdK.mirrorPairs(iz).kb]) = [ColdK.mirrorPairs(iz).kb ColdK.mirrorPairs(iz).ka];
    ColdK.mirrorW(:, iz) = wOld(pmK);
end
[~, f0K, s0K] = dd_localsearch(ColdK, D0K, DRK, oK, RandStream('mt19937ar', 'Seed', 1402));
asPinnedK = s1K.moves == 377 && abs(f1K / 0.003300900012 - 1) < 1e-9 && s0K.moves == 387 && abs(f0K / 0.003299922546 - 1) < 1e-9;
T = add(T, 'speed', 'Local search of the case with the collision: 377 moves with exact keys, as the search with exact row codes of the Python port; 387 with the old hash', ...
    asPinnedK || (abs(f1K / 0.003300900012 - 1) < 0.01 && abs(f0K / 0.003299922546 - 1) < 0.01), ...
    sprintf('%d moves, objective %.7g; old hash %d moves, %.7g%s', s1K.moves, f1K, s0K.moves, f0K, ...
    ternary(asPinnedK, '', ' (not the pinned numbers, but objectives within 1%: this can happen on another processor or numerical library)')));
% a design with a single column is searched (it was not, without the table of all tasks: no row was ever computed)
sp1K = struct('alternatives', {{'a', 'none'}}, 'rows', 6, 'balance', 'none', 'unique', false);
sp1K.attributes = struct('x', [1 2 3 4]);
sp1K.model = struct('type', 'mnl', 'utility', struct('a', 'asc + b_x.dummy*x'), 'priors', struct('asc', 0.2, 'b_x', [0.3 0.5 0.9]));
C1K = dd_compile(sp1K);
Cs1K = dd_searchmodel(C1K, oK);
DR1K = dd_draws(Cs1K, 1, 1, 1, 'sobol', 0);
[D1K, f1K, s1K] = dd_localsearch(Cs1K, [1; 1; 1; 2; 3; 4], DR1K, oK, RandStream('mt19937ar', 'Seed', 1), {}, false);
[D2K, f2K, s2K] = dd_localsearch(dd_fastplan(Cs1K, DR1K, true), [1; 1; 1; 2; 3; 4], DR1K, oK, RandStream('mt19937ar', 'Seed', 1), {}, false);
fStartK = dd_crit(sum(dd_rowinfo(Cs1K.model(1), dd_X(Cs1K.model(1), [1; 1; 1; 2; 3; 4]), DR1K(1)), 3), Cs1K.model(1), 'd');
T = add(T, 'speed', 'A design with a single column is searched, with and without the table of all tasks', ...
    C1K.K == 1 && s1K.moves >= 1 && f1K < fStartK * 0.95 && isequal(D1K, D2K) && f1K == f2K && isequal(s1K, s2K), ...
    sprintf('%.6g -> %.6g, %d move(s)', fStartK, f1K, s1K.moves));


% ======================= 13. defects found when the toolbox was ported to Python =================
% (checks of this feature go between this line and the next section)
% Every check here failed before its correction. The numbers in brackets are those of the list of
% findings of the port (line by line, against MATLAB's numbers).
% ---- Ngene translator (32 to 36)
ngX = ['design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;model: U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] ' ...
    '+ b_seat[0.3] * seats[0,1,2] / U(tram) = b_fare * fare + b_wait * wait + b_seat * seats '];
msgX = '';
try
    dce_ngene([ngX ';reject: (bus.fare = 30 and tram.fare = 30 $']);
catch errX
    msgX = [errX.identifier ' ' errX.message];
end
spX = dce_ngene([ngX ';reject: (bus.fare = 30 and tram.fare = 30) $']);
T = add(T, 'fixes', 'Ngene: a bracket that is not closed in ;reject, ;require, ;cond or a label is a syntax error that quotes the rule (it used to drop a character: fare = 30 became fare == 3)', ...
    startsWith(msgX, 'dce:ngene:syntax') && contains(msgX, ';reject rule ''(bus.fare = 30 and tram.fare = 30''') && contains(msgX, 'never closed') && ...
    isequal(spX.reject, {'(bus.fare == 30 & tram.fare == 30)'}) && ...
    throws(@() dce_ngene([ngX ';require: bus.fare = 30) or tram.fare = 10 $']), 'dce:ngene:syntax') && ...
    throws(@() dce_ngene([ngX ';cond: if(bus.fare = 30, bus.wait = [5,10) $']), 'dce:ngene:syntax') && ...
    throws(@() dce_ngene(strrep(ngX, ';model:', ';model(M1:')), 'dce:ngene:syntax') && ...
    throws(@() dce_ngene(strrep(ngX, 'b_fare[-0.05] * fare[10,20,30]', 'b_fare[-0.05 * fare[10,20,30]')), 'dce:ngene:syntax'), msgX);
spX = dce_ngene(strrep([ngX '$'], ';eff = (mnl,d)', ';eff = (mnl,d) ;alg = swap(stop = total(2 mins))'));
T = add(T, 'fixes', 'Ngene: ;alg = all is refused, ;rows = 1,2 is not read as 12 rows, an infinite range of levels and an alternative called 1 are errors of the translator', ...
    throws(@() dce_ngene(strrep([ngX '$'], ';eff = (mnl,d)', ';eff = (mnl,d) ;alg = all')), 'dce:ngene:unsupported') && spX.search.MaxTime == 120 && ...
    throws(@() dce_ngene(strrep([ngX '$'], ';rows = 12', ';rows = 1,2')), 'dce:ngene:unsupported') && ...
    throws(@() dce_ngene(strrep([ngX '$'], 'seats[0,1,2]', 'seats[0:inf:1]')), 'dce:ngene:unsupported') && ...
    throws(@() dce_ngene('design ;alts = 1, 2 ;rows = 8 ;model: U(1) = b[0.1] * x[0,1] / U(2) = b * x $'), 'dce:ngene:unsupported'), '');
spX = dce_ngene(strrep([ngX ';cond: if(bus.fare = 30, bus.wait = 5) $'], ';rows = 12 ;eff = (mnl,d)', ';rows = all ;fact'));
spE = dce_ngene(strrep([ngX ';cond: if(bus.fare = 30, bus.wait = 5) $'], ';rows = 12 ;eff = (mnl,d)', ';rows = all ;fact'), 'Emulate', true);
T = add(T, 'fixes', 'Ngene: a full factorial without a number of rows and a nesting ;cond translates (no level counts), also with Emulate', ...
    strcmp(spX.type, 'full') && ~isfield(spX, 'rows') && ~isfield(spX, 'frequency') && isscalar(spX.reject) && ~isfield(spE, 'frequency'), '');
ngS = ['design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;cond: if(season = 1 and bus.fare = 30, bus.wait = 5) ;model: U(bus) = b_fare[-0.05] * fare[10,20,30] * season[0,1] ' ...
    '+ b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare * season[season] + b_wait * wait $'];
spX = dce_ngene(ngS);
spE = dce_ngene(ngS, 'Emulate', true);
ngL = ['design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;cond: if(bus.fare = 30, bus.comfort = 1) ;model: U(bus) = b_fare[-0.05] * fare[10,20,30] + b_c[0.2] * comfort[1] ' ...
    '/ U(tram) = b_fare * fare + b_c * comfort[1] $'];
spL = dce_ngene(ngL, 'Emulate', true);
spN = dce_ngene(strrep(strrep(ngX, ';rows = 12', ';rows = 18'), ';model:', ';cond: if(bus.fare > 0, bus.wait > 100) ;model:'), 'Emulate', true);
okX = true;
try
    dd_compile(spE);
    dd_compile(spL);
catch
    okX = false;
end
T = add(T, 'fixes', 'Ngene with Emulate: a rule that also names a scenario variable gets a note instead of a MATLAB error, and no level counts that the compiler refuses or that are NaN', ...
    isequal(spE.reject, spX.reject) && any(contains(spE.notes, 'cannot be evaluated with these attributes alone')) && isequal(spE.frequency, spX.frequency) && okX && ...
    isequal(fieldnames(spL.frequency), {'fare'}) && isequal(spL.frequency.fare.bus.min(:)', [4 4 4]) && ...
    ~any(contains(spN.notes, 'NaN')) && ~isfield(spN.frequency.wait, 'bus'), '');
% ---- simulated data of one respondent or one task per block (39)
spP = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 3);
spP.attributes = struct('access', [0 1], 'quality', [0 1 2], 'cost', [10 20 30]);
spP.model.utility = struct('a', 'b_q*quality + b_access*access + b_cost*cost', 'b', 'b_q*quality + b_access*access + b_cost*cost', 'sq', 'asc_sq');
spP.model.priors = struct('b_q', 0.4, 'b_access', 0.25, 'b_cost', -0.05, 'asc_sq', 0.1);
VP = [0 1 30 1 2 20; 1 0 10 0 2 30; 1 2 20 0 0 10; 0 2 10 1 1 30; 1 1 30 0 2 10; 0 0 20 1 1 10; 1 2 30 0 1 20; 0 1 10 1 0 20; 0 2 20 1 0 30; 1 0 20 0 1 30; 1 1 10 0 0 20; 0 0 30 1 2 10];
rP = dce_evaluate(spP, VP, 'Blocks', repmat((1:3)', 4, 1), 'Verbose', 0);
r1P = dce_evaluate(spP, VP, 'Blocks', (1:12)', 'Verbose', 0);
okX = true;
detX = '';
try
    sa = dce_simulate(rP, 'Respondents', 3, 'Replications', 2, 'Data', true, 'Verbose', 0);
    sb = dce_simulate(rP, 'Respondents', 3, 'Replications', 2, 'Verbose', 0);
    sc = dce_simulate(r1P, 'Respondents', 24, 'Replications', 2, 'Data', true, 'Verbose', 0);
    da = sa.data;
    dc = sc.data;
    okX = height(da) == 3 * 4 * 3 && isequal(unique(da.Respondent)', 1:3) && sum(da.Chosen) == 12 && isequaln(sa.parameters, sb.parameters) && ...
        all(accumarray(da.Respondent, da.Block, [], @(v) isscalar(unique(v)))) && ...
        height(dc) == 24 * 1 * 3 && isequal(unique(dc.Task)', 1:12) && sum(dc.Chosen) == 24 && isequal(dc.Block, dc.Task);
catch errX
    okX = false;
    detX = errX.message;
end
T = add(T, 'fixes', 'dce_simulate with Data: one respondent in a block, and blocks of one task, give the table of choices (it stopped with a table error)', okX, detX);
% ---- coefficients that no design can tell apart (1 to 4)
z = struct('alternatives', {{'car', 'bus'}}, 'rows', 12, 'scenario', {{'season'}});
z.attributes = struct('time', [20 30 40], 'cost', [2 4 6], 'season', [0 1]);
z.fixed.car = struct('time', 1e17, 'cost', 2e17);
z.model.utility = struct('car', 'b_tc*time + b_cc*cost + b_s*season', 'bus', 'b_time*time + b_cost*cost + b_s*season');
z.model.priors = struct('b_time', -0.04, 'b_cost', -0.2, 'b_s', 0.1, 'b_tc', -1e-18, 'b_cc', -1e-18);
okX = true;
msgX = {};
try
    msgX = dd_identify(dd_compile(z));
catch
    okX = false;
end
T = add(T, 'fixes', 'Identification: regressors of the order 1e17 in one dependency next to another dependency do not stop the check (rref leaves an empty row)', ...
    okX && isscalar(msgX) && contains(msgX{1}, 'b_s has no variation'), '');
zc = struct('alternatives', {{'car', 'bus', 'train'}}, 'rows', 18);
zc.attributes = struct('time', [2 20 30 40], 'cost', [3 4 6]);
zc.altLevels = struct('bus', struct('time', [20 30 40]), 'train', struct('time', [20 30 40]));
zc.fixed.car = struct('time', 2, 'cost', 3);
zc.model.utility = struct('car', 'asc_car + b_tc*time + b_cc*cost', 'bus', 'b_time*time + b_cost*cost', 'train', 'asc_train + b_time*time + b_cost*cost');
zc.model.priors = struct('b_time', -0.04, 'b_cost', -0.2, 'asc_train', 0.1, 'asc_car', 0.2, 'b_tc', -0.03, 'b_cc', -0.2);
[msgX, stopX] = dd_identify(dd_compile(zc));
zd = zc;                                        % a level with decimals: exact arithmetic is not possible, so nothing is certified
zd.attributes.time = [2.5 20 30 40];
zd.fixed.car.time = 2.5;
[msgD, stopD] = dd_identify(dd_compile(zd));
T = add(T, 'fixes', 'Identification: an exact dependency with the weights 3 and -2 is certain too (whole numbers after doubling), one with decimals stays a warning', ...
    isscalar(stopX) && isscalar(msgX) && contains(stopX{1}, 'asc_car, b_cc cannot be told apart') && contains(stopX{1}, 'b_tc - 0.6667 x b_cc') && ...
    isempty(stopD) && isscalar(msgD) && contains(msgD{1}, 'may not be identified'), '');
zu = struct('alternatives', {{'car', 'bus', 'train'}}, 'rows', 18);
zu.attributes = struct('time', [20 30 40 2e7], 'cost', [2 4 6]);
zu.altLevels = struct('bus', struct('time', [20 30 40]), 'train', struct('time', [20 30 40]));
zu.fixed.car = struct('time', 2e7);
zu.model.utility = struct('car', 'asc_car + b_tc*time + b_cost*cost', 'bus', 'b_time*time + b_cost*cost', 'train', 'asc_train + b_time*time + b_cost*cost');
zu.model.priors = struct('b_time', -0.04, 'b_cost', -0.2, 'asc_train', 0.1, 'asc_car', 0.2, 'b_tc', -1e-8);
[msgX, stopX] = dd_identify(dd_compile(zu));
T = add(T, 'fixes', 'Identification: a level of 20 million does not hide the second coefficient of a dependency (the message named one coefficient and was a warning)', ...
    isscalar(stopX) && isscalar(msgX) && contains(stopX{1}, 'asc_car, b_tc cannot be told apart') && ~contains(msgX{1}, 'no variation') && ...
    throws(@() dce_design(zu, 'Verbose', 0), 'dce:search:notIdentified'), '');
zf = struct('alternatives', {{'a', 'sq'}}, 'rows', 4, 'unique', false);
zf.attributes = struct('q', [0 1 2]);
zf.altLevels.a = struct('q', [1 2]);
zf.fixed.sq = struct('q', 0);
zf.model.utility = struct('a', 'b_q.dummy*q', 'sq', 'asc_sq');
zf.model.priors = struct('b_q', [0.3 0.5], 'asc_sq', 0.2);
[msgX, stopX] = dd_identify(dd_compile(zf));
T = add(T, 'fixes', 'Identification: feasible tasks that give fewer observations than the model has coefficients are reported (the model was skipped without a word)', ...
    isempty(stopX) && isscalar(msgX) && contains(msgX{1}, 'cannot be identified by any design') && contains(msgX{1}, '2 feasible choice task(s) give at most 2'), '');
% ---- panel model without random coefficients (12, 13); probabilities below the smallest number (14, 38)
spQ = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 2);
spQ.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [10 20 30 40]);
uQ = 'b_q*quality + b_acc*access + b_cost*cost';
spQ.model = struct('type', 'rppanel', 'utility', struct('a', uQ, 'b', uQ, 'sq', 'asc_sq'), ...
    'priors', struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', -0.03, 'asc_sq', 0.2), 'random', struct('b_q', 'fixed', 'b_acc', 'fixed'));
VQ = [0 0 20 0 1 40; 1 0 10 1 1 30; 1 0 10 0 0 20; 1 1 40 0 0 40; 2 0 20 1 1 20; 2 0 10 2 1 10; 2 1 40 2 0 30; 1 0 30 2 0 10; 1 0 20 0 1 40; 0 1 30 0 0 10; 1 1 10 2 0 10; 0 0 30 0 1 30];
bQ = repmat([1; 2], 6, 1);
spM = spQ;
spM.model.type = 'mnl';
spM.model = rmfield(spM.model, 'random');
rM = dce_evaluate(spM, VQ, 'Blocks', bQ, 'Verbose', 0);
rE = dce_evaluate(spQ, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalNoiseReps', 0);
okX = true;
detX = '';
try
    rS = dce_evaluate(spQ, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalNoiseReps', 0, 'PanelExactMax', 100, 'EvalPanelRespondents', 20000);
    detX = sprintf('D-error with simulated sequences %.4f, exact %.4f', rS.models.Derror, rE.models.Derror);
    okX = abs(rS.models.Derror / rE.models.Derror - 1) < 0.05 && contains(rS.models.method, 'simulated respondents');
catch errX
    okX = false;
    detX = errX.identifier;
end
T = add(T, 'fixes', 'Panel model without random coefficients: its sequences can be simulated (it asked for respondents that were there), and it is the multinomial logit', ...
    okX && relErr(rE.models.information, rM.models.information) < 1e-10, detX);
T = add(T, 'fixes', 'Panel model without random coefficients: a note says that PanelIntegration has no effect, and the advice does not warn about draws that are not used', ...
    any(contains(rE.notes, 'without random coefficients')) && strcmp(rE.models.panelIntegration.integration, 'prior') && ...
    ~any(contains({rE.advice.text}, 'same draws for all choice')) && ~any(contains(rM.notes, 'without random coefficients')), '');
spU = spQ;                                      % a cost coefficient in the wrong unit: the programmes are never chosen
spU.model.priors.b_cost = -100;
spU.model.random = struct('b_q', 'normal(0.4)', 'b_acc', 'normal(0.5)');
rU = dce_evaluate(spU, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalNoiseReps', 0, 'PanelIntegration', 'prior', 'EvalRandomDraws', 64);
rI = dce_evaluate(spU, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalNoiseReps', 0, 'EvalRandomDraws', 64);
spR = spM;                                      % the same for a cross-sectional mixed logit: 0/0 in dd_rowinfo
spR.model.type = 'rp';
spR.model.random = struct('b_q', 'normal(0.4)');
spR.model.priors.b_cost = -100;
rR = dce_evaluate(spR, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalRandomDraws', 16);
whyX = @(r) any(contains(r.notes, 'utilities of the alternatives differ by 4000')) && any(contains(r.notes, 'In task ')) && ...
    any(contains({r.advice(strcmp({r.advice.level}, 'warning')).text}, 'so that one choice is certain there'));
spH = spQ;
spH.model.random = struct('b_q', 'normal(0.4)', 'b_acc', 'normal(0.5)');
rH13 = dce_evaluate(spH, VQ, 'Blocks', bQ, 'Verbose', 0, 'EvalNoiseReps', 0, 'EvalRandomDraws', 64);
% (the information of these designs was NaN until the second review of 0.6.0, section 14, U8: a choice that is certain adds
% nothing, and here every task is one, so the information is zero and the design still does not identify the model)
T = add(T, 'fixes', 'A prior that makes choices certain (utilities 4000 apart, probabilities that are no numbers any more): the design is "not identified" with the reason, the size and the task, in a note and in the advice', ...
    ~rU.models.identified && all(isfinite(rU.models.information(:))) && whyX(rU) && ~rI.models.identified && whyX(rI) && ...
    ~rR.models.identified && all(isfinite(rR.models.information(:))) && whyX(rR) && ...
    rH13.models.identified && ~any(contains(rH13.notes, 'utilities of the alternatives differ')), '');
% ---- full factorial (15 to 18)
spF = struct('alternatives', {{'left', 'right'}}, 'type', 'full');
spF.attributes = struct('quality', [1 2 3], 'price', [10 20 30]);
spF.model.utility = struct('left', 'b_q*quality + b_p*price', 'right', 'b_q*quality + b_p*price');
spF.model.priors = struct('b_q', 0.5, 'b_p', -0.05);
spB = spF;
spB.blocks = 3;
rB = dce_full(spB, 'Verbose', 0);
rN = dce_full(spB, 'Verbose', 0, 'Block', false);
rD = dce_design(spB, 'Verbose', 0, 'Block', false);
T = add(T, 'fixes', 'dce_full: spec.blocks is checked before it is used (text stopped MATLAB, 0 and 0.5 meant no blocks), and Block = false leaves the tasks in one block', ...
    throws(@() dce_full(setfield(spF, 'blocks', 'two'), 'Verbose', 0), 'dce:spec:blocks') && throws(@() dce_full(setfield(spF, 'blocks', 0.5), 'Verbose', 0), 'dce:spec:blocks') && ...
    throws(@() dce_full(setfield(spF, 'blocks', 0), 'Verbose', 0), 'dce:spec:blocks') && max(dce_full(setfield(spF, 'blocks', 1), 'Verbose', 0).blocks) == 1 && ...
    max(rB.blocks) == 3 && ~isempty(rB.blocking) && max(rN.blocks) == 1 && isempty(rN.blocking) && max(rD.blocks) == 1 && ...
    isequal(sortrows(rN.levels), sortrows(rB.levels)), ''); %#ok<SFLD>
msgX = '';
try
    dce_full(spF, 'Verbose', 0, 'Constraints', false, 'Rows', 60, 'MaxRows', 50.5);
catch errX
    msgX = errX.message;
end
rX = dce_full(spF, 'Verbose', 0, 'Constraints', false, 'Rows', 10);
msgY = '';
try
    dce_full(spF, 'Verbose', 0, 'Constraints', false, 'Rows', 100);
catch errX
    msgY = errX.message;
end
T = add(T, 'fixes', 'dce_full: the messages fit the case (a fraction above MaxRows, a fraction of the raw factorial, MaxRows that is not whole, Constraints = NaN)', ...
    contains(msgX, 'The random fraction asked for has 60 choice tasks (limit MaxRows = 50.5)') && ...
    strcmp(rX.search.construction, 'random fraction of the full factorial: 10 of 81 possible choice tasks (constraints not applied)') && ...
    contains(msgY, 'the full factorial has only 81 choice tasks') && throws(@() dce_full(spF, 'Verbose', 0, 'Constraints', NaN), 'dce:options:value') && ...
    dce_full(setfield(spF, 'rows', 4), 'Verbose', 0).rows == 9, msgX); %#ok<SFLD>
% ---- blocking (22)
VB = [3 3 60 1 3 50; 3 5 50 1 1 50; 2 3 40 3 3 60; 1 1 60 3 3 40; 1 1 40 2 5 60; 3 1 50 1 5 40; 2 5 50 2 1 60; 1 3 60 3 5 40; 2 5 40 2 1 50; ...
      1 1 50 2 5 50; 3 5 40 1 1 60; 3 5 50 2 1 50; 2 1 40 3 5 60; 2 3 60 1 3 40; 1 3 40 3 3 50; 3 3 60 1 3 40; 2 1 60 2 5 40; 1 5 50 3 1 60];
[~, oB] = dce_block(VB, 2, 'Verbose', false);
gX = cell(1, 4);
[gX{:}] = ndgrid(1:3, 1:3, 1:2, 1:2);
[~, oG] = dce_block(cell2mat(cellfun(@(v) v(:), gX, 'UniformOutput', false)), 3, 'Verbose', false, 'Restarts', 20);
T = add(T, 'fixes', 'dce_block: the table of candidates and the restarts show the Psi of the result (99.9999988 stood next to 100 for the same blocks)', ...
    oB.Psi == 100 && oB.candidates.Psi(oB.candidates.Chosen) == oB.Psi && max(oB.search.restartPsi) == 100 && ...
    oG.Psi == 100 && max(oG.search.restartPsi) == 100 && oG.candidates.Psi(oG.candidates.Chosen) == 100 && ~any(oG.search.restartPsi < 100 & oG.search.restartPsi > 99.999), ...
    sprintf('%.10f %.10f', max(oB.candidates.Psi), max(oG.candidates.Psi)));
okX = false;
try
    dce_block(VB, 2, 'Verbose', false, 'Restarts', 0);
catch errX
    okX = strcmp(errX.identifier, 'dce_block:options');
end
try
    dce_block(VB, 2, 'Verbose', false, 'Iterations', 2.5);
    okX = false;
catch errX
    okX = okX && strcmp(errX.identifier, 'dce_block:options');
end
T = add(T, 'fixes', 'dce_block: Restarts and Iterations that are no whole numbers are refused with an identifier of dce_block', okX, '');
% ---- advice (23, 24, 25)
spA = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 2);
spA.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
spA.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
spA.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
spA.model.utility = struct('a', uQ, 'b', uQ, 'sq', 'asc_sq');
spA.model.priors = struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', -0.03, 'asc_sq', 0.2);
nA = zeros(1, 4);
vA = {'auto', 'off', "OFF", false};
for i = 1:4
    spA.dominance = vA{i};
    rA = dce_evaluate(spA, VQ, 'Blocks', bQ, 'Verbose', 0);
    nA(i) = nnz(contains({rA.advice.text}, 'a designed alternative and sq are identical or'));
end
T = add(T, 'fixes', 'Advice: dominance = ''off'' counts as false (the remark on tasks no better than the status quo is for the default only)', isequal(nA, [1 0 0 0]), mat2str(nA));
T = add(T, 'fixes', 'Shares in messages: one that is not exactly 0 or 100 per cent is never printed as such', ...
    isequal({dd_pct(0), dd_pct(1), dd_pct(0.42), dd_pct(0.00175), dd_pct(1 - 0.00175), dd_pct(1e-5), dd_pct(1 - 1e-5), dd_pct(0.0004, 1), dd_pct(1e-6, 1), dd_pct(0.99996, 1), dd_pct(0.5, 1)}, ...
    {'0%', '100%', '42%', '0.2%', '99.8%', 'under 0.1%', 'over 99.9%', '0.04%', 'under 0.01%', 'over 99.99%', '50.0%'}), '');
spS = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'balance', 'none');
spS.attributes = struct('x1', 0:5, 'x2', 0:5, 'x3', 0:5, 'x4', 0:5);
spS.model.utility = struct('a', 'bx1*x1 + bx2*x2 + bx3*x3 + bx4*x4', 'b', 'bx1*x1 + bx2*x2 + bx3*x3 + bx4*x4');
spS.model.priors = struct('bx1', -0.1, 'bx2', 0.2, 'bx3', -0.3, 'bx4', 0.1);
spS.reject = {'a.x1 ~= b.x2', 'a.x3 < 3', 'b.x4 > 1 | a.x4 > 1', 'a.x2 > 0 & b.x1 > 0'};
adS = dd_advice(dd_compile(spS));
rateS = cell(1, 12);
for i = 1:12
    ai = dd_advice(dd_compile(spS));
    rateS{i} = regexp(ai(1).text, 'at about (.*?) per second', 'tokens', 'once');
    rateS{i} = rateS{i}{1};
end
T = add(T, 'fixes', 'Advice: 2939 feasible tasks of 1.7 million are 0.2%, not 0%, and the constraints exclude 99.8%, not 100%', ...
    contains(adS(1).text, '2939 of them feasible (0.2%)') && any(contains({adS.text}, 'The constraints exclude 99.8% of all possible choice tasks')), '');
T = add(T, 'fixes', 'Advice: the measured speed behind the time of an exhaustive search is the fastest of several timings (twelve calls give at most two different figures)', ...
    numel(unique(rateS)) <= 2, strjoin(unique(rateS), ', '));
% ---- report, export, evaluation (27, 28, 29)
spO = struct('alternatives', {{'alt1', 'alt2'}}, 'rows', 8, 'type', 'orthogonal');
spO.attributes = struct('range', [100 200], 'price', [10 20], 'charge', [1 2]);
spO.model.utility = struct('alt1', 'b1*range + b2*price + b3*charge', 'alt2', 'b1*range + b2*price + b3*charge');
spO.model.priors = struct('b1', 0.01, 'b2', -0.05, 'b3', 0.2);
rO = dce_design(spO, 'Verbose', 0);
lineO = regexp(dce_report(rO), 'Largest correlation[^\n]*', 'match', 'once');
lineP = regexp(dce_report(rP), 'Largest correlation[^\n]*\((.*?), (.*?)\)', 'tokens', 'once');
T = add(T, 'fixes', 'Report: with all correlations zero the line does not name one column twice', ...
    strcmp(lineO, 'Largest correlation between design columns: 0.00 (no two columns are correlated)') && numel(lineP) == 2 && ~strcmp(lineP{1}, lineP{2}), lineO);
rX = rP;
rX.models(1).tRatio(1) = Inf;
rX.models(1).Sestimate(2) = -Inf;
rX.probabilities(1, 1) = Inf;
fX = dce_export(rX, fullfile(tmp, 'fixes'), 'Name', 'inf', 'Formats', {'xlsx'}, 'Verbose', false);
fP = dce_export(rP, fullfile(tmp, 'fixes'), 'Name', 'fine', 'Formats', {'xlsx', 'csv'}, 'Verbose', false);
MX = readtable(fX.xlsx, 'Sheet', 'Models');
PX = readtable(fX.xlsx, 'Sheet', 'Probabilities');
NX = readcell(fX.xlsx, 'Sheet', 'Notes');
NP = readcell(fP.xlsx, 'Sheet', 'Notes');
T = add(T, 'fixes', 'Export: an infinite number on any sheet of the workbook is an empty cell with a note (writetable stores 65535 for Inf and -Inf)', ...
    isnan(MX.t_N1(1)) && isnan(MX.N_for_t196(2)) && isnan(PX.P_a(1)) && ~any(MX{:, vartype('numeric')} == 65535, 'all') && ...
    contains(NX{end}, 'Models.t_N1, Models.N_for_t196, Probabilities.P_a') && size(NX, 1) == size(NP, 1) + 1 && ~any(contains(NP(:, 1), 'Infinite')), NX{end});
spE = rmfield(spP, 'blocks');
rA = dce_evaluate(spE, VP, 'Verbose', 0);
fA = dce_export(rA, fullfile(tmp, 'fixes'), 'Name', 'oneblock', 'Formats', {'csv'}, 'Verbose', false);
rB = dce_evaluate(spE, fA.design, 'Verbose', 0);
rC = dce_evaluate(spP, fP.design, 'Verbose', 0);
T = add(T, 'fixes', 'dce_evaluate: an exported design without blocks, evaluated again from its file, keeps the specification and its hash (the Block column of ones added blocks = 1)', ...
    strcmp(rA.specHash, rB.specHash) && ~isfield(rB.spec, 'blocks') && rB.models.Derror == rA.models.Derror && strcmp(rC.specHash, rP.specHash) && rC.spec.blocks == 3, ...
    [rA.specHash ' ' rB.specHash]);
% ---- starts that cannot be built (37); exhaustive search and MaxTime
spI = struct('alternatives', {{'a', 'sq'}}, 'rows', 4, 'dominance', false);
spI.attributes = struct('x', [0 1], 'y', [0 1]);
spI.fixed.sq = struct('x', 0, 'y', 0);
spI.model.utility = struct('a', 'b_x*x + b_y*y', 'sq', 'asc_sq');
spI.model.priors = struct('b_x', 0.4, 'b_y', -0.3, 'asc_sq', 0.1);
spI.frequency = struct('x', struct('exact', [3 1]), 'y', struct('exact', [3 1]));
msgX = '';
try
    dd_precheck(dd_compile(spI), false);
catch errX
    msgX = [errX.identifier ' ' errX.message];
end
spJ = spI;                                      % counts 3 and 1 allowed as a maximum of 3: three distinct tasks at most
spJ.frequency = struct('x', struct('min', [1 1], 'max', [3 1]), 'y', struct('min', [0 0], 'max', [4 4]));
msgY = '';
try
    dd_precheck(dd_compile(spJ), false);
catch errX
    msgY = [errX.identifier ' ' errX.message];
end
spK = spI;
spK.frequency = struct('x', struct('exact', [2 2]), 'y', struct('exact', [2 2]));
spL = struct('alternatives', {{'a', 'b'}}, 'rows', 6, 'dominance', false);       % too many tasks to list: the message of the starts
spL.attributes = struct('x', 1:6, 'y', 1:6, 'z', 1:6, 'w', 1:6);
spL.model.utility = struct('a', 'bx*x + by*y + bz*z + bw*w', 'b', 'bx*x + by*y + bz*z + bw*w');
spL.model.priors = struct('bx', 0.1, 'by', 0.1, 'bz', -0.1, 'bw', -0.1);
fqL = struct('exact', [6 0 0 0 0 0]);
spL.frequency = struct('x', fqL, 'y', fqL, 'z', fqL, 'w', fqL);
msgL = '';
try
    dd_initial(dd_compile(spL), RandStream('mt19937ar', 'Seed', 1));
catch errX
    msgL = [errX.identifier ' ' errX.message];
end
T = add(T, 'fixes', 'Level frequencies that force a repeated task are named as the cause, with what to change (the message read "100.0% are feasible (excluded by: )")', ...
    startsWith(msgX, 'dce:search:infeasible') && contains(msgX, 'force a repeated choice task: level 0 of a.x must appear at least 3 times, but only 2 feasible') && ...
    contains(msgX, 'spec.unique = false') && startsWith(msgY, 'dce:search:infeasible') && contains(msgY, 'at most 3 distinct feasible choice tasks fit') && ...
    ~dd_precheck(dd_compile(spK), false) && isequal(size(dd_initial(dd_compile(spK), RandStream('mt19937ar', 'Seed', 1))), [4 2]) && ...
    startsWith(msgL, 'dce:search:infeasible') && contains(msgL, 'without repeating a choice task') && ~contains(msgL, '(excluded by: )'), msgX);
spT = struct('alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none');
spT.attributes = struct('x', [0 1], 'y', [0 1 2]);
spT.model.utility = struct('a', 'bx*x + by*y', 'b', 'bx*x + by*y');
spT.model.priors = struct('bx', 0.3, 'by', -0.2);
rT = dce_design(spT, 'Verbose', 0, 'Method', 'exhaustive');
okX = true;
try
    rU13 = dce_design(spT, 'Verbose', 0, 'Method', 'exhaustive', 'MaxTime', 1e-6);
    okX = isequal(rU13.levels, rT.levels);
catch
    okX = false;
end
T = add(T, 'fixes', 'Exhaustive search: a time limit that passes while the last designs are evaluated is no error (every design was evaluated)', okX, '');
% ---- command line: options of the simulation (40)
spFile = fullfile(tmp, 'fixes', 'cli_spec.json');
fid = fopen(spFile, 'w');
fprintf(fid, '%s', jsonencode(setfield(spP, 'name', 'clifix'))); %#ok<SFLD>
fclose(fid);
spW = spP;
spW.model.priors.b_cost = -0.08;
trFile = fullfile(tmp, 'fixes', 'cli_truth.json');
fid = fopen(trFile, 'w');
fprintf(fid, '%s', jsonencode(spW));
fclose(fid);
m1X = setfield(spP.model, 'name', 'first'); %#ok<SFLD>
m2X = setfield(spW.model, 'name', 'second'); %#ok<SFLD>
twFile = fullfile(tmp, 'fixes', 'cli_two.json');
fid = fopen(twFile, 'w');
fprintf(fid, '%s', jsonencode(setfield(rmfield(setfield(spP, 'name', 'clitwo'), 'model'), 'models', {m1X, m2X}))); %#ok<SFLD>
fclose(fid);
qX = {'Restarts', 1, 'Kicks', 0, 'Simulate', true, 'Respondents', 60, 'Replications', 10};
txt = evalc(['c1 = dce_cli(spFile, fullfile(tmp, ''fixes'', ''c1''), qX{:}, ''Seed'', 7, ''Truth'', trFile, ''Data'', true); ' ...
    'c2 = dce_cli(twFile, fullfile(tmp, ''fixes'', ''c2''), qX{:}, ''Model'', ''second''); ' ...
    'c3 = dce_cli(twFile, fullfile(tmp, ''fixes'', ''c3''), qX{:}, ''SimModel'', 2);']);
sD = dce_simulate(dce_evaluate(spFile, c1.files.design, 'Verbose', 0), 'Truth', trFile, 'Seed', 7, 'Respondents', 60, 'Replications', 10, 'Data', true, 'Verbose', 0);
dC = readtable(c1.files.simulated);
T = add(T, 'fixes', 'dce_cli: Truth, Data and Model reach the simulation, and Seed is also its seed (the simulation always ran with seed 1, the first model and the priors as truth)', ...
    c1.seed == 7 && c1.simulation.seed == 7 && isequal([c1.simulation.parameters.Truth], [0.4 0.25 -0.08 0.1]) && ...
    max(abs([c1.simulation.parameters.MeanEstimate]' - sD.parameters.MeanEstimate)) < 1e-12 && height(dC) == height(sD.data) && isequal(dC.Chosen, sD.data.Chosen) && ...
    contains(txt, 'Simulated choices saved to: ') && strcmp(c2.simulation.model, 'second') && strcmp(c3.simulation.model, 'second') && c2.simulation.seed == 1, '');
fclose(fopen(fullfile(tmp, 'fixes', 'c1', 'other_simulated.csv'), 'w'));
txt = evalc(['e1 = throws(@() dce_cli(spFile, fullfile(tmp, ''fixes'', ''e1''), ''Restarts'', 1, ''Kicks'', 0, ''Model'', 1), ''dce:options:value''); ' ...
    'e2 = throws(@() dce_cli(spFile, fullfile(tmp, ''fixes'', ''e2''), ''Restarts'', 1, ''Kicks'', 0, ''Truth'', trFile), ''dce:options:value''); ' ...
    'e3 = throws(@() dce_cli(twFile, fullfile(tmp, ''fixes'', ''e3''), qX{:}, ''Model'', 1, ''SimModel'', 2), ''dce:options:value''); ' ...
    'e4 = throws(@() dce_cli(spFile, fullfile(tmp, ''fixes'', ''e4''), qX{:}, ''Data'', ''yes''), ''dce:options:value''); ' ...
    'e5 = throws(@() dce_cli(spFile, fullfile(tmp, ''fixes'', ''c1''), qX{:}, ''Name'', ''other'', ''Data'', true), ''dce:export:exists'');']); %#ok<NASGU>
T = add(T, 'fixes', 'dce_cli: Model without an update or a simulation, options of the simulation without Simulate, Model next to SimModel, Data that is no true or false, and an existing file of choices are errors', ...
    e1 && e2 && e3 && e4 && e5, '');
% ---- orthogonal designs (45 to 48)
spO = struct('alternatives', {{'left', 'right'}}, 'rows', 12);
spO.attributes = struct('quality', [1 2 3], 'price', [10 20 30], 'extra', [0 1]);
uO = 'b_q*quality + b_p*price + b_e*extra';
spO.model.utility = struct('left', uO, 'right', uO);
spO.model.priors = struct('b_q', 0.5, 'b_p', -0.05, 'b_e', 0.2);
okX = true;
for v = {-5, 0, 1, 12.5, NaN, Inf, 'x', [12 24]}
    okX = okX && throws(@() dce_orthogonal(setfield(spO, 'rows', v{1}), 'Verbose', 0), 'dce:spec:rows'); %#ok<SFLD>
end
for v = {0, 0.5, NaN, 'two', [2 3], 2.5}
    okX = okX && throws(@() dce_orthogonal(setfield(spO, 'blocks', v{1}), 'Verbose', 0), 'dce:spec:blocks'); %#ok<SFLD>
end
rO1 = dce_orthogonal(setfield(spO, 'blocks', 2), 'Verbose', 0); %#ok<SFLD>
rO2 = dce_orthogonal(setfield(spO, 'blocks', 2), 'Verbose', 0, 'Block', false); %#ok<SFLD>
T = add(T, 'fixes', 'dce_orthogonal: rows and blocks of the specification are checked before they are used, and Block = false leaves the tasks in one block', ...
    okX && max(rO1.blocks) == 2 && max(rO2.blocks) == 1 && isempty(rO2.blocking) && rO2.search.orthogonal && ~rO2.search.blockInArray, '');
T = add(T, 'fixes', 'dce_orthogonal: Tries, Orders and MaxRows without an end are refused', ...
    throws(@() dce_orthogonal(spO, 'Verbose', 0, 'Tries', Inf), 'dce:options:value') && throws(@() dce_orthogonal(spO, 'Verbose', 0, 'Type', 'sequential', 'Orders', Inf), 'dce:options:value') && ...
    throws(@() dce_orthogonal(spO, 'Verbose', 0, 'MaxRows', Inf), 'dce:options:value'), '');
spQ2 = spO;                                     % the second alternative has another number of levels: no sequential design
spQ2.altLevels.right = struct('quality', [1 2]);
spQ2.type = 'orthogonal-sequential';
sqFile = fullfile(tmp, 'fixes', 'cli_seq.json');
fid = fopen(sqFile, 'w');
fprintf(fid, '%s', jsonencode(spQ2));
fclose(fid);
txt = evalc('eC = throws(@() dce_cli(sqFile, '''', ''Check'', true), ''dce:orthogonal:type'');');
T = add(T, 'fixes', 'Check mode: a sequential orthogonal design that the construction refuses is refused by dce_check too, with the same error', ...
    throws(@() dce_check(spQ2), 'dce:orthogonal:type') && throws(@() dce_design(spQ2, 'Verbose', 0), 'dce:orthogonal:type') && ...
    isstruct(dce_check(setfield(spQ2, 'type', 'orthogonal'))) && isstruct(dce_check(setfield(spO, 'type', 'orthogonal-sequential'))) && eC && ...
    contains(txt, '"ok":false') && contains(txt, 'dce:orthogonal:type'), ''); %#ok<SFLD>
spR2 = spO;
spR2.model.type = 'rp';
spR2.model.random = struct('b_q', 'normal(0.3)');
rO3 = dce_orthogonal(spR2, 'Verbose', 0, 'Type', 'sequential', 'Orders', 5, 'EvalRandomDraws', 32);
rO4 = dce_orthogonal(spO, 'Verbose', 0, 'Type', 'sequential', 'Orders', 5);
spN8 = struct('alternatives', {{'left', 'right'}}, 'rows', 5);          % eight columns of 3 levels: no orthogonal array of 9 rows
spN8.attributes = struct('q1', [1 2 3], 'q2', [1 2 3], 'q3', [1 2 3], 'q4', [1 2 3]);
spN8.model.utility = struct('left', 'b1*q1 + b2*q2 + b3*q3 + b4*q4', 'right', 'b1*q1 + b2*q2 + b3*q3 + b4*q4');
spN8.model.priors = struct('b1', 0.1, 'b2', 0.2, 'b3', -0.1, 'b4', -0.2);
rO5 = dce_orthogonal(spN8, 'Verbose', 0, 'MaxRows', 9, 'Tries', 1);
T = add(T, 'fixes', 'dce_orthogonal: notes say that a first model other than a multinomial logit ranks the row orders by the constraints only, and that another Seed can find an array that was missed', ...
    any(contains(rO3.notes, 'is not a multinomial logit, so the row order was chosen only for the fewest tasks')) && ~any(contains(rO4.notes, 'is not a multinomial logit')) && ...
    ~rO5.search.orthogonal && any(contains(rO5.notes, 'More ''Tries'', another ''Seed'' or a larger ''MaxRows'' may find one')), '');
% ---- reader of .ngd files (50 to 52), and line ends of a script
ngdX = fullfile(tmp, 'fixes', 'mark.ngd');
fid = fopen(ngdX, 'w');
fwrite(fid, [239 187 191 double(sprintf('Design\tx\r\n1\t5\r\n2\t6\r\n'))]);
fclose(fid);
dX = dce_readngd(ngdX);
d2X = dce_readngd(ngdX, int8(2));
T = add(T, 'fixes', 'dce_readngd: a byte order mark at the start of the file does not hide the column Design (two designs were read as one)', ...
    isequal(size(dX), [1 1]) && isequal(dX.Properties.VariableNames, {'x'}) && dX.x == 5 && d2X.x == 6, '');
oneX = fullfile(tmp, 'fixes', 'one.ngd');
fid = fopen(oneX, 'w');
fprintf(fid, 'x\ty\n1\t2\n3\t4\n');
fclose(fid);
msgX = '';
try
    dce_readngd(ngdX, 3);
catch errX
    msgX = [errX.identifier ' ' errX.message];
end
okX = startsWith(msgX, 'dce:ngd:design') && contains(msgX, 'holds 2 design(s), numbered 1, 2 in its column Design') && contains(msgX, '3 was requested') && height(dce_readngd(oneX, 1)) == 2;
for v = {0, -1, 1.5, NaN, '2', [1 2]}
    okX = okX && throws(@() dce_readngd(ngdX, v{1}), 'dce:ngd:design');
end
T = add(T, 'fixes', 'dce_readngd: the number of the design is checked, also for a file without the column Design, and the error says which designs the file holds', ...
    okX && throws(@() dce_readngd(oneX, 2), 'dce:ngd:design'), msgX);
dupX = fullfile(tmp, 'fixes', 'dup.ngd');
fid = fopen(dupX, 'w');
fprintf(fid, 'x\tx\n1\t2\n3\t4\n');
fclose(fid);
rowX = fullfile(tmp, 'fixes', 'row.ngd');
fid = fopen(rowX, 'w');
fprintf(fid, 'Row\ty\n1\t2\n3\t4\n');
fclose(fid);
crX = fullfile(tmp, 'fixes', 'cr.ngd');
ngC = sprintf('design\n;alts = bus, tram ? two alternatives\n;rows = 12\n;eff = (mnl,d)\n;model:\nU(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /\nU(tram) = b_fare * fare + b_wait * wait $');
fid = fopen(crX, 'w');
fwrite(fid, strrep([sprintf('Design\tx\n1\t5\n1\t7\n||||\n') ngC newline], newline, char(13)));
fclose(fid);
[dC, scC] = dce_readngd(crX);
T = add(T, 'fixes', 'dce_readngd: a column name twice or a name that a table cannot have is an error of the reader; line ends of CR alone are line ends (in an Ngene script too)', ...
    throws(@() dce_readngd(dupX), 'dce:ngd:format') && throws(@() dce_readngd(rowX), 'dce:ngd:format') && isequal(dC.x, [5; 7]) && startsWith(scC, 'design') && ...
    isequal(dce_ngene(strrep(ngC, newline, char(13))), dce_ngene(ngC)) && isequal(dce_ngene(strrep(ngC, newline, char([13 10]))), dce_ngene(ngC)) && ...
    isequal(rmfield(dce_ngene(crX), 'name'), rmfield(dce_ngene(ngC), 'name')), '');


% ======================= 14. findings of the second review of version 0.6.0 ======================
% (checks of this feature go between this line and the next section)
% An independent review of version 0.6.0 before its release listed findings U1 to U24. Every one that was
% confirmed in MATLAB and changed the code has a check here, which fails on the code as it was reviewed.
% The section uses no variable of an earlier section.
% ---- specifications used by several checks
auS = struct('alternatives', {{'a', 'b'}}, 'rows', 4);                          % two coefficients, four tasks
auS.attributes = struct('x', [0 1], 'p', [1 2 3 4]);
auS.model.utility = struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p');
auS.model.priors = struct('bx', 0.8, 'bp', -0.5);
auE = struct('names', {{'bx', 'bp'}}, 'estimates', [0.8 -0.5]);
auG = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 24, 'blocks', 3);      % a status quo, a dummy coded attribute
auG.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
auG.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
auG.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
auU = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
auG.model.utility = struct('a', auU, 'b', auU, 'sq', 'asc_sq');
auG.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
auNames = {'b_q[1]', 'b_q[2]', 'b_acc', 'b_cost', 'asc_sq'};
auSd = [0.11 0.137 0.09 0.0041 0.21];
auV = [1 0.6 0.2 -0.3 0.1; 0.6 1 0.1 -0.2 0.3; 0.2 0.1 1 0.4 0; -0.3 -0.2 0.4 1 -0.5; 0.1 0.3 0 -0.5 1] .* (auSd' * auSd);
auP = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 18, 'blocks', 3, 'balance', 'none', 'dominance', false);   % a panel mixed logit
auP.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
auP.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
auP.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
auU = 'b_q*quality + b_acc*access + b_cost*cost';
auP.model = struct('type', 'rppanel', 'utility', struct('a', auU, 'b', auU, 'sq', 'asc_sq'), ...
    'priors', struct('b_q', 0.6, 'b_acc', 0.5, 'b_cost', -0.04, 'asc_sq', 0.3), 'random', struct('b_q', 'normal(0.8)', 'b_acc', 'normal(1.0)'));
rsA = RandStream('mt19937ar', 'Seed', 10);
auPd = [randi(rsA, 3, 18, 1) - 1, randi(rsA, 2, 18, 1) - 1, 10 * randi(rsA, 4, 18, 1), randi(rsA, 3, 18, 1) - 1, randi(rsA, 2, 18, 1) - 1, 10 * randi(rsA, 4, 18, 1)];
auPb = repelem((1:3)', 6);
% ---- U1: the old cards are kept only with the blocks that the specification asks for
auBest = dce_design(auS, 'Verbose', 0, 'Method', 'exhaustive');
au1 = dce_update(setfield(auS, 'blocks', 2), auE, auBest, 'Method', 'exhaustive', 'Verbose', 0); %#ok<SFLD>
au1s = dce_update(auS, auE, auBest, 'Method', 'exhaustive', 'Verbose', 0);
T = add(T, 'audit', 'U1: dce_update keeps the old cards only with the blocks of the specification (on a tie, an old design in one block was returned where two blocks were asked for)', ...
    ~au1.kept && isequal(accumarray(au1.new.blocks(:), 1), [2; 2]) && ~au1.startUsed && any(contains(au1.notes, 'but the old design is not kept')) && ...
    au1s.kept && isequal(au1s.new.levels, auBest.levels), ...
    sprintf('criterion old %.6f, searched %.6f; blocks returned %s', au1.old.models.criterion, au1.new.models.criterion, mat2str(accumarray(au1.new.blocks(:), 1)')));
% ---- U2: names of estimates
auQ = auG;
auQ.attributes.quality = [0 -1 1];
au2 = dce_update(auQ, struct('names', {{'b_q[1]'}}, 'estimates', 0.88), [], 'Partial', true, 'Search', false, 'Verbose', 0);
au2n = dce_update(auQ, struct('names', {{'B_Q_-1', 'b_q_1', 'B_ACC', 'b cost', 'asc_sq'}}, 'estimates', [0.1 0.88 0.31 -0.04 0.25]), [], 'Search', false, 'Verbose', 0);
auC = auS;
auC.model.utility = struct('a', 'bx*x + cost*p', 'b', 'bx*x + cost*p');
auC.model.priors = struct('bx', 0.8, 'cost', -0.5);
T = add(T, 'audit', 'U2: an estimate belongs to the coefficient of its name, signs and decimal points included: b_q[1] is not given to b_q[-1], -cost is not cost; case, spaces, underscores and brackets may differ; two candidates are an error', ...
    isequal(au2.spec.model.priors.b_q, [0.35 0.88]) && isequal(au2n.spec.model.priors.b_q, [0.1 0.88]) && au2n.spec.model.priors.b_acc == 0.31 && au2n.spec.model.priors.b_cost == -0.04 && ...
    throws(@() dce_update(auC, struct('names', {{'bx', '-cost'}}, 'estimates', [0.8 0.5]), [], 'Search', false, 'Verbose', 0), 'dce:update:missing') && ...
    throws(@() dce_update(auQ, struct('names', {{'B_Q_1', 'b_q_1'}}, 'estimates', [1 2]), [], 'Partial', true, 'Search', false, 'Verbose', 0), 'dce:update:unknown'), ...
    sprintf('priors of b_q[-1], b_q[1]: %s', mat2str(au2.spec.model.priors.b_q)));
% ---- U3: a result of the package DCE says what its parameters are
auX = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'blocks', 3, 'dominance', false);
auX.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
auX.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), 'priors', struct('bx', 0.5, 'bp', log(0.4)), ...
    'random', struct('bp', '-lognormal(0.3)'));                                 % a negative lognormal price coefficient
auN = auX;
auN.model.priors.bp = -0.4;
auN.model.random = struct('bx', 'normal(0.4)');                                 % a normal coefficient of x
auMnl = struct('bhat', [0.5 -0.02]', 'ihess', diag([0.1 0.005].^2), 'EstimOpt', struct('NVarA', 2, 'NamesA', {{'bx'; 'bp'}}));
auLn = struct('bhat', [0.5 -0.9 0 0.3]', 'ihess', diag([0.1 0.05 1 0.04].^2), 'EstimOpt', struct('NVarA', 2, 'NamesA', {{'x'; 'minus price'}}, 'Dist', [-1; 1], 'FullCov', 0));
auNo = struct('bhat', [6.2 0.36 -5 0]', 'ihess', diag([1 0.02 1.2 1].^2), 'EstimOpt', struct('NVarA', 2, 'NamesA', {{'x'; 'minus price'}}, 'Dist', [0; -1], 'FullCov', 0));
auNl = auNo;
auNl.EstimOpt.Dist = [1; -1];
mapL = @(s) {'bx', 'x', 1; 'bp', 'minus price', s; 'sd(bp)', 'sd(minus price)', 1};
mapN = @(s) {'bx', 'x', 0.1; 'bp', 'minus price', -1; 'sd(bx)', 'sd(x)', s};
au3 = dce_update(auX, auLn, [], 'Map', mapL(-1), 'Search', false, 'Verbose', 0);
au3n = dce_update(auN, auNo, [], 'Map', mapN(-0.1), 'Search', false, 'Verbose', 0);
T = add(T, 'audit', 'U3: a result of the package DCE: a coefficient in levels is no prior for the mean of a logarithm, nor the reverse; a positive lognormal needs the sign in the map for a negative one; mean and spread need one scale', ...
    throws(@() dce_update(auX, auMnl, [], 'Search', false, 'Verbose', 0), 'dce:update:results') && ...
    throws(@() dce_update(auN, auNl, [], 'Map', mapN(0.1), 'Search', false, 'Verbose', 0), 'dce:update:results') && ...
    throws(@() dce_update(auX, auLn, [], 'Map', mapL(1), 'Search', false, 'Verbose', 0), 'dce:update:map') && ...
    throws(@() dce_update(auN, auNo, [], 'Map', mapN(1), 'Search', false, 'Verbose', 0), 'dce:update:map') && ...
    au3.spec.model.priors.bp == -0.9 && strcmp(au3.spec.model.random.bp, '-lognormal(0.3)') && ...
    abs(au3n.spec.model.priors.bx - 0.62) < 1e-15 && strcmp(au3n.spec.model.random.bx, 'normal(0.5)'), '');
% ---- U4: an estimation of the package DCE that failed
auRes = struct('bhat', [0.15 1.05 0.55 -0.05 -0.25]', 'ihess', auV, 'std', sqrt(diag(auV)), 'EstimOpt', struct('NVarA', 5, 'NamesA', {auNames'}, 'RobustStd', 0), ...
    'diagnostics', struct('Identified', true, 'MaxNewtonStepSE', 4e-6), 'HessDiagnostics', struct('ValidInference', true));
auBad = {setfield(auRes, 'diagnostics', struct('Identified', false, 'MaxNewtonStepSE', NaN)), ...       % not identified
    setfield(auRes, 'HessDiagnostics', struct('ValidInference', false)), ...                            % no valid standard errors
    setfield(auRes, 'diagnostics', struct('Identified', true, 'MaxNewtonStepSE', 0.5)), ...             % not converged
    setfield(auRes, 'EstimOpt', setfield(auRes.EstimOpt, 'RobustStd', 1)), ...                          % ihess is the sandwich covariance
    rmfield(setfield(setfield(auRes, 'ihess', nan(5)), 'std', nan(5, 1)), {'diagnostics', 'HessDiagnostics'})}; %#ok<SFLD>   % no standard error at all
ok4 = true;
for i = 1:numel(auBad)
    ok4 = ok4 && throws(@() dce_update(auG, auBad{i}, [], 'Search', false, 'Verbose', 0), 'dce:update:results');
end
au4 = dce_update(auG, auRes, [], 'Search', false, 'Verbose', 0);
auOne = auRes;
auOne.ihess(3, :) = NaN;
auOne.ihess(:, 3) = NaN;
auOne.std(3) = NaN;                                                             % one coefficient without a standard error
au4o = dce_update(auG, auOne, [], 'Search', false, 'Verbose', 0);
T = add(T, 'audit', 'U4: a result of the package DCE that is not identified, has no valid or no standard errors, did not converge or has robust standard errors is an error (it became fixed priors, or a prior with the sandwich covariance)', ...
    ok4 && au4.correlated && max(abs(au4.spec.model.priorCovariance.matrix - auV), [], 'all') < 1e-15 && ...
    au4o.spec.model.priors.b_acc == 0.55 && any(contains(au4o.notes, 'b_acc has no standard error')), '');
% ---- U5: a zero variance with covariances that are not zero
auZ = [1 0.2; 0.2 0];
pc5 = @(V) setfield(auS, 'model', setfield(auS.model, 'priorCovariance', struct('names', {auE.names}, 'matrix', V))); %#ok<SFLD>
T = add(T, 'audit', 'U5: a covariance matrix with a variance of zero and a covariance in its row is not one (the test was made after the row had been taken out)', ...
    throws(@() dd_compile(pc5(auZ)), 'dce:spec:priorCovariance') && ...
    throws(@() dce_update(auS, setfield(auE, 'covariance', auZ), [], 'Search', false, 'Verbose', 0), 'dce:update:estimates') && ...
    isequal(dd_compile(pc5([1 0; 0 0])).model.pcov.names, {'bx'}), sprintf('smallest eigenvalue of [1 0.2; 0.2 0]: %.4f', min(eig(auZ)))); %#ok<SFLD>
% ---- U6: a partial update and the correlated prior of the other parameters
auCor = auG;
auCor.model.priorCovariance = struct('names', {auNames}, 'matrix', auV);
au6 = dce_update(auCor, struct('names', {{'asc_sq'}}, 'estimates', 0.1, 'se', 0.15), [], 'Partial', true, 'Search', false, 'Verbose', 0);
au6c = dd_compile(au6.spec);
T = add(T, 'audit', 'U6: a partial update leaves the parameters without an estimate their correlated prior (they became independent), with zero covariances to the updated ones and a note', ...
    isequal(au6c.model.pcov.names, auNames(1:4)) && max(abs(au6c.model.pcov.V - auV(1:4, 1:4)), [], 'all') < 1e-15 && isequal(au6.spec.model.priors.b_q, [0.35 0.6]) && ...
    strcmp(au6.spec.model.priors.asc_sq, 'N(0.1, 0.15)') && any(contains(au6.notes, 'keep the covariances')), '');
% ---- U7: constants are decided model by model
au7 = struct('alternatives', {{'a', 'none'}}, 'rows', 4, 'constants', false, 'balance', 'none', 'dominance', false);
au7.attributes = struct('x', [0 1], 'p', [1 2 3]);
auM1 = struct('name', 'one', 'utility', struct('a', 'bp + bx*x'), 'priors', struct('bp', 0.3, 'bx', 0.8));       % bp is its constant
auM2 = struct('name', 'two', 'utility', struct('a', 'bx*x + bp*p'), 'priors', struct('bp', -0.5, 'bx', 0.8));    % bp is its price coefficient
auD = [1 1; 0 1; 1 3; 0 2];
pr7 = 1 ./ (1 + exp(-(auD * [0.8; -0.5])));
I7 = auD' * (auD .* (pr7 .* (1 - pr7)));                  % information matrix of model two, from first principles
e12 = dce_evaluate(setfield(au7, 'models', {auM1, auM2}), auD, 'Verbose', 0); %#ok<SFLD>
e21 = dce_evaluate(setfield(au7, 'models', {auM2, auM1}), auD, 'Verbose', 0); %#ok<SFLD>
e2 = dce_evaluate(setfield(au7, 'model', rmfield(auM2, 'name')), auD, 'Verbose', 0); %#ok<SFLD>
ew = dce_evaluate(setfield(au7, 'models', {auM1, setfield(auM2, 'wtp', 'bp')}), auD, 'Verbose', 0); %#ok<SFLD>
T = add(T, 'audit', 'U7: with constants = false a name that is a constant in one model stays in the criterion of a model in which it is the coefficient of an attribute (its D-error was that of the other coefficients alone), in either order of the models', ...
    abs(det(I7)^(-1/2) - 1.20127643) < 1e-8 && abs(e12.models(2).Derror / det(I7)^(-1/2) - 1) < 1e-12 && abs(e21.models(1).Derror / det(I7)^(-1/2) - 1) < 1e-12 && ...
    abs(e2.models.Derror / det(I7)^(-1/2) - 1) < 1e-12 && all(e12.models(2).inCriterion) && nnz(e12.models(1).inCriterion) == 1 && ...
    e12.models(1).Derror == e21.models(2).Derror && strcmp(ew.models(2).costCoefficient, 'bp'), ...
    sprintf('D-error of model two %.8f (over bx alone %.8f)', e12.models(2).Derror, [1 0] * (I7 \ [1; 0])));
% ---- U8: a probability below the smallest number; a mixed logit without random coefficients
au8 = struct('alternatives', {{'a', 'none'}}, 'rows', 3, 'balance', 'none', 'dominance', false, 'unique', false);
au8.attributes.x = [1 1000 1001];
au8.model = struct('type', 'rp', 'utility', struct('a', 'bx*x'), 'random', struct('bx', 'fixed'), 'priors', struct('bx', -1));
e8r = dce_evaluate(au8, [1; 1000; 1001], 'Verbose', 0);
au8.model.type = 'rppanel';
e8p = dce_evaluate(au8, [1; 1000; 1001], 'PanelIntegration', 'prior', 'EvalNoiseReps', 0, 'Verbose', 0);
au8 = struct('alternatives', {{'a', 'none'}}, 'rows', 6, 'balance', 'none', 'dominance', false, 'unique', false);
au8.attributes = struct('x', [1 2 3 1000 1001], 'z', [0 1]);
au8.model = struct('type', 'rp', 'utility', struct('a', 'bx*x + bz*z'), 'random', struct('bz', 'normal(0.3)'), 'priors', struct('bx', -1, 'bz', 0.5));
auD8 = [1 0; 2 1; 3 0; 1 1; 1000 0; 1001 1];             % the last two tasks: the alternative is never chosen
f8r = dce_evaluate(au8, auD8, 'Verbose', 0);
g8r = dce_evaluate(setfield(au8, 'rows', 4), auD8(1:4, :), 'Verbose', 0); %#ok<SFLD>
au8.model.type = 'rppanel';
f8p = dce_evaluate(au8, auD8, 'PanelIntegration', 'prior', 'EvalNoiseReps', 0, 'Verbose', 0);
g8p = dce_evaluate(setfield(au8, 'rows', 4), auD8(1:4, :), 'PanelIntegration', 'prior', 'EvalNoiseReps', 0, 'Verbose', 0); %#ok<SFLD>
T = add(T, 'audit', 'U8: a task in which a probability is below the smallest number adds nothing and leaves the information of the other tasks (rp, and rppanel with PanelIntegration prior, returned NaN and "not identified"); one coefficient and none random is evaluated', ...
    max(abs([e8r.models.Derror e8p.models.Derror] / (exp(1) + 2 + exp(-1)) - 1)) < 1e-10 && f8r.models.identified && f8p.models.identified && ...
    abs(f8r.models.Derror / g8r.models.Derror - 1) < 1e-10 && abs(f8p.models.Derror / g8p.models.Derror - 1) < 1e-10, ...
    sprintf('D-error %.12f = e + 2 + 1/e; with a random coefficient %.8f and %.8f', e8r.models.Derror, f8r.models.Derror, f8p.models.Derror));
au8 = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 2);
au8.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [10 20 30 40]);
au8.model = struct('type', 'rppanel', 'utility', struct('a', auU, 'b', auU, 'sq', 'asc_sq'), ...
    'priors', struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', -0.03, 'asc_sq', 0.2), 'random', struct('b_q', 'fixed', 'b_acc', 'fixed'));
auD8 = [0 0 20 0 1 40; 1 0 10 1 1 30; 1 0 10 0 0 20; 1 1 40 0 0 40; 2 0 20 1 1 20; 2 0 10 2 1 10; 2 1 40 2 0 30; 1 0 30 2 0 10; 1 0 20 0 1 40; 0 1 30 0 0 10; 1 1 10 2 0 10; 0 0 30 0 1 30];
s8 = dce_simulate(dce_evaluate(au8, auD8, 'Blocks', repmat([1; 2], 6, 1), 'Verbose', 0, 'EvalNoiseReps', 0), 'Estimate', 'mxl', 'Respondents', 200, 'Replications', 3, 'Draws', 50, 'Verbose', 0);
T = add(T, 'audit', 'Found with U8: a panel model without random coefficients is estimated in dce_simulate with Estimate ''mxl'' (it stopped with an error of MATLAB)', ...
    s8.converged == 1 && all(isfinite(s8.parameters.MeanEstimate)), sprintf('%.0f%% of the replications estimated', 100 * s8.converged));
% ---- U9: the covariance of the mixed logit estimates is that of the final point
r9 = dce_evaluate(auP, auPd, 'Blocks', auPb, 'Verbose', 0, 'EvalNoiseReps', 0);
C9 = dd_compile(r9.spec, true, [6; 6; 6]);
M9 = C9.model(1);
X9 = dd_X(M9, r9.levels);
n9 = [120; 120; 120];
rsA = RandStream('mt19937ar', 'Seed', 102);
Y9 = cell(1, 3);
for b = 1:3
    B9 = dd_betas(M9, M9.b0, M9.s0(M9.ridx), randn(rsA, M9.Pr, n9(b)));
    U9 = reshape(pagemtimes(X9(:, :, r9.blocks == b), reshape(B9, M9.P, 1, 1, [])), 3, 6, []);
    [~, y9] = max(U9 - log(-log(rand(rsA, 3, 6, n9(b)))), [], 1);
    Y9{b} = reshape(y9, 6, n9(b));
end
K9 = dd_mxlsetup(C9, 1, X9, r9.blocks, n9, 200, 1, 'sobol');
[th9, V9, ok9] = dd_mxlfit(M9, K9, Y9, [M9.b0; M9.s0(M9.ridx)]);
H9 = zeros(M9.Pt);
for j = 1:M9.Pt
    e9 = zeros(M9.Pt, 1);
    e9(j) = 1e-4 * max(1 / M9.xs(j), abs(th9(j)));        % the step of dd_mxlfit, which scales the parameters by 1 ./ xs
    [~, gp9] = dd_mxlloglik(M9, K9, Y9, th9 + e9);
    [~, gm9] = dd_mxlloglik(M9, K9, Y9, th9 - e9);
    H9(:, j) = (gm9 - gp9) / (2 * e9(j));
end
T = add(T, 'audit', 'U9: dd_mxlfit returns the inverse of the observed Hessian at the estimates themselves (it could be the Hessian of the point before the last Newton step)', ...
    ok9 && relErr(V9, inv((H9 + H9') / 2)) < 1e-9, sprintf('relative difference from the Hessian differentiated again at the estimates %.1e', relErr(V9, inv((H9 + H9') / 2))));
% ---- U10: two models with one name, the respondents in the comparison, quantiles with Inf
auT = rmfield(auS, 'model');
auT.rows = 8;
auT.dominance = false;
auT.models = {struct('name', 'same', 'utility', auS.model.utility, 'priors', struct('bx', 0.8, 'bp', -0.5)), ...
    struct('name', 'same', 'utility', auS.model.utility, 'priors', struct('bx', 0.1, 'bp', -0.05))};
auOld = dce_design(auT, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0);
auEs = struct('names', {{'bx', 'bp'}}, 'estimates', [0.8 -0.5], 'se', [0.2 0.1]);
au10 = dce_update(auT, auEs, auOld, 'Model', 1, 'Search', false, 'Verbose', 0);
auT1 = rmfield(auT, 'models');
auT1.model = rmfield(auT.models{1}, 'name');
au10u = dce_update(auT1, auEs, auOld.design, 'Restarts', 2, 'Kicks', 2, 'Verbose', 0);
T = add(T, 'audit', 'U10: a model name that two models share is an error in dce_update and dce_simulate (the first was taken); the comparison gives every model its own respondents; the share of draws with fewer respondents comes with the number of draws behind it', ...
    throws(@() dce_update(auT, auEs, auOld, 'Model', 'same', 'Search', false, 'Verbose', 0), 'dce:update:model') && ...
    throws(@() dce_simulate(auOld, 'Model', 'same', 'Respondents', 100, 'Replications', 2, 'Verbose', 0), 'dce:simulate:model') && ...
    au10.comparison(2).respondentsOld == au10.old.sampleSize(2).respondents && au10.comparison(1).respondentsOld == au10.old.sampleSize(1).respondents && ...
    au10.comparison(1).respondentsOld ~= au10.comparison(2).respondentsOld && au10u.comparison.draws.nComparableRespondents == au10u.comparison.draws.n, ...
    sprintf('respondents of the two models %d and %d', au10.comparison(1).respondentsOld, au10.comparison(2).respondentsOld));
T = add(T, 'audit', 'U10: the quantiles of the comparison are numbers for values with Inf (the median of 1, 2, Inf was NaN), and unchanged for finite values', ...
    dd_quant([1 2 Inf], 0.5) == 2 && dd_quant([1 2 Inf Inf], 0.95) == Inf && dd_quant([Inf Inf], 0.5) == Inf && dd_quant([1 Inf], 0.05) == Inf && ...
    dd_quant(1:4, 0.5) == 2.5 && dd_quant(1:5, 0.25) == 2 && dd_quant(0:100, 0.05) == 5 && dd_quant(7, 0.95) == 7 && isnan(dd_quant([], 0.5)), '');
% ---- U11: the simulation predicts with the settings of the result it was given
e11 = dce_evaluate(auP, auPd, 'Blocks', auPb, 'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 512, 'EvalNoiseReps', 0, 'Verbose', 0);
s11 = dce_simulate(e11, 'Estimate', 'mxl', 'Respondents', 150, 'Replications', 2, 'Draws', 100, 'Verbose', 0);
T = add(T, 'audit', 'U11: dce_simulate predicts the standard errors with the integration settings of the result it was given, also where they were options of the call (it used the defaults: another draw type, other draws)', ...
    strcmp(s11.estimation.drawType, 'halton') && max(abs(s11.parameters.PredictedSE ./ (e11.models.se(:) / sqrt(50)) - 1)) < 1e-9 && ...
    e11.evaluationOptions.EvalRandomDraws == 512 && strcmp(e11.evaluationOptions.PanelIntegration, 'prior'), ...
    sprintf('largest relative difference %.1e', max(abs(s11.parameters.PredictedSE ./ (e11.models.se(:) / sqrt(50)) - 1))));
% ---- U12: three interchangeable alternatives
au12 = struct('alternatives', {{'a', 'b', 'c'}}, 'rows', 3);
au12.attributes.x = [0 1 2];
au12.model.utility = struct('a', 'bx*x', 'b', 'bx*x', 'c', 'bx*x');
au12.model.priors.bx = 0;
r12 = dce_design(au12, 'Method', 'exhaustive', 'Verbose', 0);
q12 = dce_design(au12, 'Verbose', 0, 'Restarts', 2, 'Kicks', 2);
au12t = struct('alternatives', {{'a', 'b'}}, 'rows', 4);
au12t.attributes.x = [0 1 2];
au12t.model.utility = struct('a', 'bx*x', 'b', 'bx*x');
au12t.model.priors.bx = 0;
T = add(T, 'audit', 'U12: three interchangeable alternatives: the three rotations of one task are a design, and the check before the search does not refuse it (it counted 1 distinct task of 6); with one pair the count stays exact', ...
    isfinite(r12.objective) && isempty(r12.checks.duplicateTasks) && r12.checks.frequenciesOK && isempty(q12.checks.duplicateTasks) && numel(dd_compile(au12).mirrorPairs) == 3 && ...
    throws(@() dce_design(au12t, 'Verbose', 0), 'dce:search:infeasible'), sprintf('design %s', mat2str(r12.design{:, 3:end})));
% ---- U13: a repetition of the evaluation that is not finite
au13 = struct('alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none', 'dominance', false);
au13.attributes.x = [0 1 2];
au13.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x', 'b', 'bx*x'), 'priors', struct('bx', 0.6), 'random', struct('bx', 'normal(0.5)'));
pg13 = [];
for seed = 1:25                   % two simulated respondents: an evaluation in which both make the same choices has a singular information matrix
    e13 = dce_evaluate(au13, [0 2; 2 1; 1 0], 'Verbose', 0, 'PanelExactMax', 1, 'EvalPanelRespondents', 2, 'PanelIntegration', 'prior', 'EvalNoiseReps', 3, 'Seed', seed);
    pg13 = e13.models.panelIntegration;
    if ~isempty(pg13.repetitions) && any(~isfinite(pg13.repetitions.criterion)) && any(isfinite(pg13.repetitions.criterion(2:end)))
        break
    end
end
w13 = {e13.advice(strcmp({e13.advice.level}, 'warning')).text};
T = add(T, 'audit', 'U13: when a repetition of the panel evaluation is not finite there is no noise figure, and the advice and the report say so (the figure was computed from the other repetitions, 0 for the values 1, 1, Inf)', ...
    ~isempty(pg13.repetitions) && any(~isfinite(pg13.repetitions.criterion)) && isfinite(e13.models.criterion) && isnan(pg13.se) && all(isnan(pg13.seInterval)) && ...
    pg13.repetitions.evaluations == 4 && any(contains(w13, 'are not finite')) && contains(dce_report(e13), 'Simulation noise: not given'), ...
    sprintf('seed %d: evaluations %s', seed, mat2str(pg13.repetitions.criterion(:)', 4)));
% ---- U17: the statistic of a model on the command line
f17 = fullfile(tmp, 'audit_spec.json');
fid = fopen(f17, 'w'); fprintf(fid, '%s', jsonencode(auS)); fclose(fid);
t17 = evalc('s17 = dce_cli(f17, fullfile(tmp, ''audit''), ''Restarts'', 1, ''Kicks'', 0);');
j17 = jsondecode(extractAfter(t17, 'DCE_RESULT '));
T = add(T, 'audit', 'U17: DCE_RESULT names the statistic of every model (stat), which the instructions for agents tell them to read', ...
    isfield(s17.models, 'stat') && strcmp(s17.models(1).stat, 'fixed') && strcmp(j17.models.stat, 'fixed'), '');
% ---- U18: the pinned searches
p18 = [pinnedSearch('abc', 2, 1, 'abc', 2, 1), pinnedSearch('abc', 2, 2, 'abc', 2, 1), pinnedSearch('abc', 2, NaN, 'abc', 2, 1), ...
    pinnedSearch('abd', 3, 1 + 1e-12, 'abc', 2, 1), pinnedSearch('abd', 3, 1.005, 'abc', 2, 1), pinnedSearch('abd', 3, 1.02, 'abc', 2, 1), pinnedSearch('abd', 3, NaN, 'abc', 2, 1)];
T = add(T, 'audit', 'U18: the comparison of a fixed search with its pinned result fails for another objective also when checksum and evaluations agree (it passed for twice the objective and for NaN)', ...
    isequal(p18, [true false false true true false false]), mat2str(p18));
% ---- U19: options that are counts, and switches of the command line
ok19 = true;
for o19 = {'Kicks', 'Restarts', 'BayesDraws', 'EvalBayesDraws', 'PanelPolish', 'Seed', 'Extend', 'CandidateMax', 'PanelRespondents', 'EvalPanelRespondents'}
    ok19 = ok19 && throws(@() dd_options(struct(), o19{1}, Inf), 'dce:options:value');
end
o19 = dd_options(struct(), 'Kicks', 0, 'PanelRespondents', 0, 'Seed', 0, 'MaxTime', Inf);
t19 = evalc(['e19 = throws(@() dce_cli(f17, fullfile(tmp, ''audit19''), ''Simulate'', true, ''Data'', 2), ''dce:options:value'') && ' ...
    'throws(@() dce_cli(f17, fullfile(tmp, ''audit19''), ''Simulate'', 2), ''dce:options:value'') && ' ...
    'throws(@() dce_cli(f17, fullfile(tmp, ''audit19''), ''Check'', 0.5), ''dce:options:value'');']); %#ok<NASGU>
T = add(T, 'audit', 'U19: Inf is no count (Kicks, Restarts, numbers of draws and of respondents, Seed passed and failed later) and respondents are whole numbers; Data, Simulate and Check take true, false, 1 or 0 only', ...
    ok19 && throws(@() dd_options(struct(), 'PanelRespondents', 0.5), 'dce:options:value') && throws(@() dd_options(struct(), 'EvalPanelRespondents', 100.5), 'dce:options:value') && ...
    o19.Kicks == 0 && o19.PanelRespondents == 0 && isinf(o19.MaxTime) && e19 && ~isfolder(fullfile(tmp, 'audit19')), '');
% ---- U20: dominance rules for attributes with very many levels
au20 = auS;
au20.balance = 'none';
au20.attributes.p = 1:1500;
C20 = dd_compile(au20);
rsA = RandStream('mt19937ar', 'Seed', 1);
D20 = [randi(rsA, 2, 5000, 1), randi(rsA, 1500, 5000, 1), randi(rsA, 2, 5000, 1), randi(rsA, 1500, 5000, 1)];
[ok20, why20] = dd_rowok(C20, D20);
[okR, whyR] = refRowok(C20, D20);
C20s = dd_compile(auS);
T = add(T, 'audit', 'U20: the tables of the dominance rules are limited to two million pairs of levels in all (they took 5 bytes for every pair of levels); beyond that tasks are compared one by one, with the same answers', ...
    isfield(C20.dom, 'direct') && all([C20.dom.direct]) && ~any([C20s.dom.direct]) && isequal(ok20, okR) && isequal(why20, whyR) && any(why20 == 3) && any(why20 == 4) && any(ok20), ...
    sprintf('%d of 5000 random tasks feasible', nnz(ok20)));


% ======================= 15. would a design for multinomial logits serve a mixed logit? =========
% (checks of this feature go between this line and the next section)
% The section uses no variable of an earlier section except tmp, the folder for files.
mxS = struct();
mxS.name = 'mxl';
mxS.alternatives = {'a', 'b', 'sq'};
mxS.rows = 12;
mxS.blocks = 3;
mxS.attributes = struct('q', [0 1 2], 'e', [0 1 2], 'acc', [0 1], 'cost', [0 10 20 40]);
mxS.altLevels = struct('a', struct('cost', [10 20 40]), 'b', struct('cost', [10 20 40]));
mxS.fixed.sq = struct('q', 0, 'e', 0, 'acc', 0, 'cost', 0);
mxU = 'b_q.dummy*q + b_e.effects*e + b_acc*acc + b_cost*cost + b_ac*acc*cost';
mxS.model.type = 'mnl';
mxS.model.utility = struct('a', mxU, 'b', mxU, 'sq', ['asc + ' mxU]);
mxS.model.priors = struct('b_q', [0.2 0.8], 'b_e', {{0.1, 'N(0.6, 0.1)'}}, 'b_acc', 0, 'b_cost', -0.03, 'b_ac', 0.004, 'asc', 0.5);
mxC = dd_compile(mxS);
[mxM, mxRule, mxRange] = dd_mxlcompanion(mxC, [0.5 0.25]);
% expected by hand: dummy levels range 1 (0.5*0.2 = 0.1 < 0.25; 0.4), effects range 2 (0.05 < 0.125; 0.3), acc range 1,
% cost 0 (status quo) to 40 (0.015 > 0.00625), acc*cost 0 to 40 (0.002 < 0.00625), constant fixed
mxName = mxM.parNames;
mxWant = {'b_q[1]', 0.25, 'minimum', 1; 'b_q[2]', 0.4, 'relative', 1; 'b_e[1]', 0.125, 'minimum', 2; 'b_e[2]', 0.3, 'relative', 2; ...
    'b_acc', 0.25, 'minimum', 1; 'b_cost', 0.015, 'relative', 40; 'b_ac', 0.00625, 'minimum', 40; 'asc', 0, 'constant', NaN};
[~, mxAt] = ismember(mxWant(:, 1), mxName);
T = add(T, 'mxlcheck', 'Spreads of the companion model: half the prior, or a quarter of a unit of utility over the range (dummy, effects, zero prior, interaction); the constant is fixed', ...
    all(mxAt > 0) && max(abs(mxM.s0(mxAt) - cell2mat(mxWant(:, 2)))) < 1e-12 && isequal(mxRule(mxAt), mxWant(:, 3)) && ...
    isequaln(mxRange(mxAt), cell2mat(mxWant(:, 4))) && mxM.Pr == 7 && ~any(strcmp(mxM.thNames, 'sd(asc)')), '');
% the same model written into the specification
mxP = mxS;
mxP.model.type = 'rppanel';
mxP.model.priors.b_e = [0.1 0.6];
mxP.model.random = struct('b_q', {{'normal(0.25)', 'normal(0.4)'}}, 'b_e', {{'normal(0.125)', 'normal(0.3)'}}, 'b_acc', 'normal(0.25)', ...
    'b_cost', 'normal(0.015)', 'b_ac', 'normal(0.00625)');
mxCP = dd_compile(mxP);
mxSame = true;
for mxF = {'type', 'b0', 'bdist', 'rdist', 'rsign', 'sdist', 'ridx', 'Pr', 'Pt', 'thNames', 'thBase', 'isBayes', 'stat', 'eff', 'Peff', 'xs', 'exMode', 'crit'}
    mxSame = mxSame && isequal(mxM.(mxF{1}), mxCP.model.(mxF{1}));
end
T = add(T, 'mxlcheck', 'The companion model is the panel mixed logit that the specification would give', ...
    mxSame && max(abs(mxM.s0 - mxCP.model.s0)) < 1e-12, '');
% a labelled alternative: the range of a coefficient counts only where the coefficient is; coefficients taken as known stay fixed
mxL = struct('alternatives', {{'car', 'bus'}}, 'rows', 12, 'attributes', struct('time', [40 50 60], 'fare', [1 2 3]), 'exclude', {{'b_fare'}}, 'excludeMode', 'known');
mxL.model = struct('type', 'mnl', 'utility', struct('car', 'b_time*time', 'bus', 'asc + b_fare*fare'), 'priors', struct('b_time', -0.001, 'b_fare', -0.4, 'asc', 0.1));
[mxML, mxRL, mxGL] = dd_mxlcompanion(dd_compile(mxL), [0.5 0.25]);
T = add(T, 'mxlcheck', 'The range of an alternative-specific coefficient is that of its own levels; a coefficient that is taken as known has no spread', ...
    abs(mxML.s0(strcmp(mxML.parNames, 'b_time')) - 0.25 / 20) < 1e-12 && mxGL(strcmp(mxML.parNames, 'b_time')) == 20 && ...
    strcmp(mxRL{strcmp(mxML.parNames, 'b_fare')}, 'known') && mxML.Pr == 1, '');
% the numbers against a full evaluation of the same model: sequences listed, and simulated
mxS.model.priors.b_e = [0.1 0.6];
mxA = {'Verbose', 0, 'Kicks', 4, 'Restarts', 2, 'Parallel', false, 'BlockRestarts', 3};
mxR = dce_design(mxS, mxA{:});
mxK = mxR.mxlCheck;
mxE = dce_evaluate(mxP, mxR, 'Verbose', 0, 'EvalNoiseReps', 0);
mxN = mxE.models.Sestimate * 3;
mxOff = max(abs([mxK.respondentsMeans / max(mxN(1:8)), mxK.respondentsSpreads / max(mxN(9:end)), mxK.Derror / mxE.models.Derror] - 1));
mxS1 = mxS;
mxS1.blocks = 1;
mxP1 = mxP;
mxP1.blocks = 1;
mxD1 = mxR.design;
mxD1.Block(:) = 1;
mxK1 = getfield(dce_evaluate(mxS1, mxD1, 'Verbose', 0), 'mxlCheck'); %#ok<GFLD>
mxE1 = dce_evaluate(mxP1, mxD1, 'Verbose', 0, 'EvalNoiseReps', 0, 'EvalPanelDraws', 32);
mxOff1 = max(abs([mxK1.respondentsMeans / max(mxE1.models.Sestimate(1:8)), mxK1.respondentsSpreads / max(mxE1.models.Sestimate(9:end)), mxK1.Derror / mxE1.models.Derror] - 1));
T = add(T, 'mxlcheck', 'Respondents and D-error of the check against dce_evaluate of the same panel model (sequences listed: 3%; simulated: 20%)', ...
    mxK.identified && mxK.evaluation.blocksListed == 3 && mxOff < 0.03 && mxK1.evaluation.respondents >= 4000 && mxOff1 < 0.20 && ...
    strcmp(mxK.weakestSpread, mxE.models.parameters{8 + find(mxN(9:end) == max(mxN(9:end)), 1)}) && mxK.respondentsMnl == mxR.sampleSize(1).respondents, ...
    sprintf('largest difference %.1f%% and %.1f%%; %.2f and %.2f s', 100 * mxOff, 100 * mxOff1, mxK.seconds, mxK1.seconds));
% no random numbers: the same for every seed, and the global stream is left alone
mxState = RandStream.getGlobalStream().State;
mxK2 = dd_mxlcheck(dd_compile(mxS1), mxR.levels, ones(12, 1), dd_options(struct(), 'Seed', 77, 'DrawType', 'halton'));
mxStays = isequal(mxState, RandStream.getGlobalStream().State);
T = add(T, 'mxlcheck', 'The check depends on the design and its blocks only: not on the seed or the type of draws, and it leaves the random stream alone', ...
    mxStays && isequaln(rmfield(mxK1, 'seconds'), rmfield(mxK2, 'seconds')), '');
% nothing else changes
mxO = dce_design(mxS, mxA{:}, 'MxlCheck', 'off');
mxB = mxS;
mxB.model.priors.b_acc = 'N(0.3, 0.1)';
mxB1 = dce_design(mxB, mxA{:}, 'BayesDraws', 16, 'EvalBayesDraws', 64);
mxB2 = dce_design(mxB, mxA{:}, 'BayesDraws', 16, 'EvalBayesDraws', 64, 'MxlCheck', 'off');
T = add(T, 'mxlcheck', 'Every other number of a result is the same with and without the check (fixed and Bayesian priors); ''off'' leaves the field empty', ...
    isempty(mxO.mxlCheck) && isequaln(mxlRest(mxR), mxlRest(mxO)) && isequaln(mxlRest(mxB1), mxlRest(mxB2)) && mxB1.mxlCheck.priorMeansOnly && ~mxK.priorMeansOnly, '');
mxTwo = mxP;
mxTwo = rmfield(mxTwo, 'model');
mxTwo.models = {mxS.model, mxP.model};
mxT1 = dce_evaluate(mxTwo, mxR, 'Verbose', 0, 'EvalNoiseReps', 0, 'EvalPanelDraws', 16);
T = add(T, 'mxlcheck', 'A specification with a mixed logit of its own has no check, no lines in the report and no remark', ...
    isempty(mxE.mxlCheck) && isempty(mxT1.mxlCheck) && ~contains(dce_report(mxT1), 'Mixed logit check') && ~any(contains({mxT1.advice.text}, 'Mixed logit check')), '');
mxFull = rmfield(mxL, 'rows');
mxFull.type = 'full';
mxOrt = mxL;
mxOrt.type = 'orthogonal';
mxOrt.rows = 9;
mxF1 = dce_design(mxFull, 'Verbose', 0);
mxF2 = dce_design(mxOrt, 'Verbose', 0);
mxFull.attributes = struct('time', 1:12, 'fare', 1:12);
mxF3 = dce_design(mxFull, 'Verbose', 0);
T = add(T, 'mxlcheck', 'Full factorial and orthogonal designs are checked as well, unless a respondent would answer more than 100 tasks', ...
    mxF1.mxlCheck.identified && mxF2.mxlCheck.identified && mxF3.rows == 144 && isempty(mxF3.mxlCheck), '');

% ---- the guard: two alternatives, two tasks for each respondent and no priors, where the spreads are identified only
% through the differences between the blocks
mxG = struct('alternatives', {{'a', 'b'}}, 'blocks', 9, 'rows', 18, 'attributes', struct('x', [0 1], 'z', [0 1], 'p', [0 1], 'w', [0 1 2]));
mxG.model = struct('type', 'mnl', 'utility', struct('a', 'bx*x + bz*z + bp*p + bw*w', 'b', 'bx*x + bz*z + bp*p + bw*w'), ...
    'priors', struct('bx', 0, 'bz', 0, 'bp', 0, 'bw', 0));
mxGA = {'Verbose', 0, 'Kicks', 20, 'Restarts', 6, 'Parallel', false, 'BlockRestarts', 5};
for mxRows = [18 24 12]                % which of them binds can depend on the last digit of sums, that is on the processor
    mxG.rows = mxRows;
    mxG.blocks = mxRows / 2;
    mxG1 = dce_design(mxG, mxGA{:});
    if ~mxG1.mxlCheck.identified, break, end
end
mxG2 = dce_design(mxG, mxGA{:}, 'MxlCheck', 'guard');
mxG3 = dce_evaluate(mxG, mxG2, 'Verbose', 0);
T = add(T, 'mxlcheck', 'The guard returns a design that identifies the mixed logit where the best one does not, and a valid one', ...
    ~mxG1.mxlCheck.identified && ~isempty(mxG1.mxlCheck.notIdentified) && any(contains({mxG1.advice.text}, 'does not identify a panel mixed logit')) && ...
    mxG2.mxlCheck.identified && mxG2.mxlCheck.guard.changedDesign && mxG2.mxlCheck.guard.designsChecked > 1 && mxG3.mxlCheck.identified && ...
    abs(mxG2.objective / mxG1.objective - 1 - mxG2.mxlCheck.guard.loss) < 1e-9 && mxG2.mxlCheck.guard.loss > -1e-9 && ...
    nnz(mxG2.search.candidates.Chosen) == 1 && abs(mxG3.objective / mxG2.objective - 1) < 1e-12 && mxG2.checks.constraintsOK && mxG2.checks.frequenciesOK, ...
    sprintf('%d rows: %d designs checked, D-error %.2g%% higher', mxG.rows, mxG2.mxlCheck.guard.designsChecked, 100 * mxG2.mxlCheck.guard.loss));
mxG4 = dce_design(mxG, mxGA{:}, 'MxlCheck', 'guard', 'Candidates', 1);      % the designs after the first one were not evaluated before
mxG5 = dce_evaluate(mxG, mxG4, 'Verbose', 0);
T = add(T, 'mxlcheck', 'With one candidate the guard goes on to the designs of the other starts, and the search record lists each of them', ...
    mxG4.mxlCheck.guard.designsChecked > 1 && height(mxG4.search.candidates) == mxG4.mxlCheck.guard.designsChecked && ...
    nnz(mxG4.search.candidates.Chosen) == 1 && all(isfinite(mxG4.search.candidates.Score)) && ...
    mxG4.mxlCheck.guard.passed == mxG4.mxlCheck.identified && mxG4.mxlCheck.guard.changedDesign == mxG4.mxlCheck.identified && ...
    abs(mxG5.objective / mxG4.objective - 1) < 1e-12 && mxG4.checks.constraintsOK && mxG4.checks.frequenciesOK, ...
    sprintf('%d designs checked, passed %d', mxG4.mxlCheck.guard.designsChecked, mxG4.mxlCheck.guard.passed));
mxH = dce_design(mxS, mxA{:}, 'MxlCheck', 'guard');
T = add(T, 'mxlcheck', 'The guard changes nothing where the best design passes', ...
    isequaln(mxlRest(mxH), mxlRest(mxR)) && isequaln(rmfield(mxH.mxlCheck, {'seconds', 'guard'}), rmfield(mxK, {'seconds', 'guard'})) && ...
    mxH.mxlCheck.guard.passed && ~mxH.mxlCheck.guard.changedDesign && mxH.mxlCheck.guard.designsChecked == 1, '');
mxN1 = struct('alternatives', {{'a', 'b'}}, 'blocks', 6, 'rows', 6, 'attributes', struct('x', [0 1 2], 'z', [0 1]));
mxN1.model = struct('type', 'mnl', 'utility', struct('a', 'bx*x + bz*z', 'b', 'bx*x + bz*z'), 'priors', struct('bx', 0, 'bz', 0));
mxV1 = dce_design(mxN1, 'Verbose', 0, 'Kicks', 1, 'Restarts', 2, 'BlockRestarts', 2, 'Parallel', false, 'MxlCheck', 'guard');
mxV2 = dce_design(mxN1, 'Verbose', 0, 'Kicks', 1, 'Restarts', 2, 'BlockRestarts', 2, 'Parallel', false);
mxN1.rows = 3;
mxN1.blocks = 3;
mxV3 = dce_design(mxN1, 'Verbose', 0, 'Kicks', 1, 'Restarts', 2, 'BlockRestarts', 2, 'Parallel', false, 'MxlCheck', 'guard');
mxWarn = @(r) any(strcmp({r.advice.level}, 'warning') & contains({r.advice.text}, 'Mixed logit check'));
T = add(T, 'mxlcheck', 'Where no design passes (two alternatives, one task, no priors; too few sequences) the guard returns the best design and warns', ...
    ~mxV1.mxlCheck.identified && ~mxV1.mxlCheck.guard.passed && isequal(mxV1.levels, mxV2.levels) && mxWarn(mxV1) && ~mxWarn(mxV2) && ...
    isempty(mxV1.mxlCheck.reason) && ~mxV3.mxlCheck.identified && ~isempty(mxV3.mxlCheck.reason) && mxV3.mxlCheck.guard.designsChecked == 1 && mxWarn(mxV3), '');

% ---- options, and where the numbers are
mxOp = @(varargin) dd_options(struct(), varargin{:});
T = add(T, 'mxlcheck', 'Options MxlCheck and MxlSpread: defaults, text from a command line, and dce:options:value for what they cannot take', ...
    strcmp(mxOp().MxlCheck, 'report') && isequal(mxOp().MxlSpread, [0.5 0.25]) && isequal(mxOp('MxlSpread', '[0.3, 0.1]').MxlSpread, [0.3 0.1]) && ...
    isequal(mxOp('MxlSpread', "1 0").MxlSpread, [1 0]) && strcmp(mxOp('MxlCheck', "GUARD").MxlCheck, 'guard') && ...
    throws(@() mxOp('MxlCheck', 'yes'), 'dce:options:value') && throws(@() mxOp('MxlCheck', true), 'dce:options:value') && ...
    throws(@() mxOp('MxlSpread', 0.5), 'dce:options:value') && throws(@() mxOp('MxlSpread', [0 0]), 'dce:options:value') && ...
    throws(@() mxOp('MxlSpread', [-1 0.2]), 'dce:options:value') && throws(@() mxOp('MxlSpread', [0.5 NaN]), 'dce:options:value') && ...
    throws(@() mxOp('MxlSpread', 'half'), 'dce:options:value') && throws(@() mxOp('MxlSpread', {0.5, 0.25}), 'dce:options:value'), '');
mxFile = fullfile(tmp, 'mxlcheck.json');
mxFid = fopen(mxFile, 'w');
fprintf(mxFid, '%s', jsonencode(mxS));
fclose(mxFid);
mxTxt = evalc('mxSum = dce_cli(mxFile, fullfile(tmp, ''mxlcheck''), ''Kicks'', 4, ''Restarts'', 2, ''BlockRestarts'', 3, ''Parallel'', false, ''MxlSpread'', ''0.5 0.25'');');
mxJ = jsondecode(fileread(mxSum.files.json));
mxX = readtable(mxSum.files.xlsx, 'Sheet', 'MixedLogitCheck');
mxTail = jsondecode(extractAfter(mxTxt, 'DCE_RESULT '));
T = add(T, 'mxlcheck', 'dce_cli prints the compact form; the report, the JSON file and the workbook hold the same numbers', ...
    mxTail.mxlCheck.identified && mxTail.mxlCheck.respondentsSpreads == mxK.respondentsSpreads && mxTail.mxlCheck.respondentsMeans == mxK.respondentsMeans && ...
    strcmp(mxTail.mxlCheck.weakestSpread, mxK.weakestSpread) && abs(mxTail.mxlCheck.ratioToMnl - mxK.ratioToMnl) < 1e-12 && ...
    mxJ.mxlCheck.respondentsSpreads == mxK.respondentsSpreads && numel(mxJ.mxlCheck.coefficients) == 8 && ...
    isequaln(mxX.RespondentsSpread, mxK.coefficients.RespondentsSpread) && contains(fileread(mxSum.files.report), sprintf('weakest: %s)', mxK.weakestSpread)), '');
mxEst = struct('names', {mxR.models.parameters'}, 'estimates', mxR.models.prior', 'se', 0.05 * abs(mxR.models.prior') + 0.001);
mxUp = dce_update(mxS, mxEst, mxR, 'Priors', 'fixed', 'Verbose', 0, 'Kicks', 1, 'Restarts', 1, 'BlockRestarts', 2, 'Parallel', false);
mxUo = dce_update(mxS, mxEst, mxR, 'Priors', 'fixed', 'Verbose', 0, 'Search', false, 'MxlCheck', 'off');
T = add(T, 'mxlcheck', 'dce_update: the old and the new design are checked, and the option is passed on', ...
    mxUp.old.mxlCheck.identified && mxUp.new.mxlCheck.identified && isempty(mxUo.old.mxlCheck) && ...
    throws(@() dce_update(mxS, mxEst, mxR, 'Verbose', 0, 'MxlCheck', 'maybe'), 'dce:options:value'), '');


% ======================= end of the feature sections =============================================
clear cleanup

% ---- report ------------------------------------------------------------------------
report = struct2table(T);
nFail = nnz(~report.pass);
fprintf('\n%d checks, %d failed, %.0f s\n', height(report), nFail, toc(t0));
if nFail > 0
    error('dce:selftest:failed', '%d check(s) failed.', nFail);
end
if nargout == 0
    clear report
end
end

% =============================================================================
function T = add(T, group, check, pass, detail)
T(end + 1) = struct('group', group, 'check', check, 'pass', logical(pass), 'detail', detail);
fprintf('%s  %-12s %s%s\n', ternary(pass, 'PASS', 'FAIL'), group, check, ternary(isempty(detail), '', ['  [' detail ']']));
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

function tf = throws(f, id)
tf = false;
try
    f();
catch err
    tf = strcmp(err.identifier, id);
    if ~tf
        fprintf('      (expected %s, got %s: %s)\n', id, err.identifier, err.message);
    end
end
end

function e = relErr(A, B)
e = norm(A - B, 'fro') / norm(B, 'fro');
end

function H = numHess(f, x)
n = numel(x);
H = zeros(n);
h = 1e-4 * max(abs(x), 0.1);
for a = 1:n
    for b = a:n
        ea = zeros(n, 1); ea(a) = h(a);
        eb = zeros(n, 1); eb(b) = h(b);
        H(a, b) = (f(x + ea + eb) - f(x + ea - eb) - f(x - ea + eb) + f(x - ea - eb)) / (4 * h(a) * h(b));
        H(b, a) = H(a, b);
    end
end
end

function v = ellMNL(X, b0, b)
p0 = softmaxP(X, b0);
p = softmaxP(X, b);
v = sum(p0(:) .* log(p(:)));
end

function p = softmaxP(X, B)
V = pagemtimes(X, reshape(B, size(X, 2), 1, 1, []));
V = V - max(V, [], 1);
p = exp(V);
p = p ./ sum(p, 1);
end

function v = ellRP(Mm, X, eta, th0, th)
P0 = mean(softmaxP(X, betas(Mm, th0, eta)), 4);
P = mean(softmaxP(X, betas(Mm, th, eta)), 4);
v = sum(P0(:) .* log(P(:)));
end

function v = ellPanel(Mm, X, eta, th0, th)
L0 = seqProb(X, betas(Mm, th0, eta));
L = seqProb(X, betas(Mm, th, eta));
v = sum(L0 .* log(L));
end

function B = betas(Mm, th, eta)
B = dd_betas(Mm, th(1:Mm.P), th(Mm.P + 1:end), eta);
end

function L = seqProb(X, B)
[J, ~, T] = size(X);
p = softmaxP(X, B);
lp = reshape(log(p), J, T, []);
n = J^T;
idx = (0:n - 1)';
LP = zeros(n, size(lp, 3));
for t = 1:T
    y = mod(floor(idx / J^(t - 1)), J) + 1;
    LP = LP + reshape(lp(y, t, :), n, []);
end
L = mean(exp(LP), 2);
end

function [D, V] = allTasks(C)
% Every possible choice task: level indices and level values.
g = arrayfun(@(l) 1:l, C.L, 'UniformOutput', false);
[g{:}] = ndgrid(g{:});
D = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
V = cell2mat(arrayfun(@(k) C.LV{k}(D(:, k)), 1:C.K, 'UniformOutput', false));
end

function [spec, V] = hotel()
% Hotel example and the Ngene design of Bliemer, Hess, Collins & Amaris (2026), Table 2.
spec = struct();
spec.name = 'hotel';
spec.alternatives = {'hotel1', 'hotel2'};
spec.rows = 18;
spec.attributes.purpose = [0 1];
spec.attributes.price = [240 180 120];
spec.attributes.stars = [1 3 5];
spec.attributes.meals = [0 1 2];
spec.attributes.pool = [0 1];
spec.scenario = {'purpose'};
u = 'b_price*price + b_stars.dummy*stars + b_meals.dummy*meals + b_pool.dummy*pool + b_pp*price*purpose';
spec.model.utility.hotel1 = u;
spec.model.utility.hotel2 = u;
spec.model.priors.b_price = -0.02;
spec.model.priors.b_stars = [0.4 0.7];
spec.model.priors.b_meals = [0.3 0.8];
spec.model.priors.b_pool = 0.3;
T2 = [1 0 1 2 0 1 2 1 1; 0 1 1 2 0 0 2 1 1; 1 1 1 2 1 2 0 0 0; 1 0 2 0 1 1 0 2 0; 1 0 0 1 1 1 1 0 0; 1 0 1 1 1 2 0 0 0
    0 2 0 0 1 1 1 1 0; 0 2 0 0 1 2 2 1 0; 0 1 2 0 0 0 1 2 1; 1 2 1 1 1 1 2 2 0; 1 2 0 0 0 0 2 2 1; 0 2 1 0 0 0 2 2 1
    0 1 2 1 0 0 0 2 1; 0 1 2 2 1 2 0 1 0; 1 0 2 2 0 1 1 1 1; 0 0 2 2 0 2 0 0 1; 0 1 0 1 1 0 1 0 0; 1 2 0 1 0 2 1 0 1];
price = [240 180 120];
stars = [1 3 5];
V = T2;
V(:, [2 6]) = price(T2(:, [2 6]) + 1);
V(:, [3 7]) = stars(T2(:, [3 7]) + 1);
end

function spec = speedSpec(i)
% Specifications for the checks of the quick paths of the search (section 12).
spec = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 18, 'blocks', 3);
spec.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30]);
spec.altLevels = struct('a', struct('cost', [10 20 30]), 'b', struct('cost', [10 20 30]));
spec.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
u = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
spec.model.utility = struct('a', u, 'b', u, 'sq', 'asc_sq');
spec.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
bayes = struct('b_q', {{'N(0.35,0.1)', 'N(0.6,0.15)'}}, 'b_acc', 'N(0.3,0.1)', 'b_cost', 'N(-0.03,0.01)', 'asc_sq', 'N(0.2,0.2)');
switch i
    case 2                              % Bayesian priors, mean over the draws
        spec.model.priors = bayes;
    case 3                              % median over the draws
        spec.model.priors = bayes;
        spec.model.stat = 'median';
    case 4                              % the constant is a nuisance parameter
        spec.constants = false;
    case 5                              % the constant is known
        spec.model.priors = bayes;
        spec.exclude = {'asc_sq'};
        spec.excludeMode = 'known';
    case 6                              % dominance against the fixed alternative, and a zero prior
        spec.dominance = {'a', 'b', 'sq'};
        spec.model.priors.b_acc = 0;
    case 7                              % three designed alternatives: too many possible tasks for a table
        spec.alternatives = {'a', 'b', 'c', 'sq'};
        spec.rows = 24;
        spec.attributes = struct('quality', [0 1 2 3], 'access', [0 1 2], 'cost', [0 10 20 30 40]);
        lv = struct('cost', [10 20 30 40]);
        spec.altLevels = struct('a', lv, 'b', lv, 'c', lv);
        u = 'b_q*quality + b_acc*access + b_cost*cost';
        spec.model.utility = struct('a', u, 'b', u, 'c', u, 'sq', 'asc_sq');
        spec.model.priors = struct('b_q', 0.3, 'b_acc', 0.25, 'b_cost', -0.03, 'asc_sq', 0.2);
    case 8                              % level frequencies with room: whole tasks are replaced
        spec.frequency.quality = struct('min', 4, 'max', 8);
        spec.frequency.cost = struct('min', 4, 'max', 8);
    case 9                              % 15 design columns, 60 rows: the specification in which two tasks shared a hash value
        spec = struct('alternatives', {{'a', 'b', 'c', 'sq'}}, 'rows', 60, 'blocks', 10);
        spec.attributes = struct('forest', [0 1 2 3], 'water', [0 1 2], 'paths', [0 1], 'jobs', [0 50 100], 'cost', [0 10 20 40 60 80 100]);
        lv = struct('cost', [10 20 40 60 80 100]);
        spec.altLevels = struct('a', lv, 'b', lv, 'c', lv);
        spec.fixed.sq = struct('forest', 0, 'water', 0, 'paths', 0, 'jobs', 0, 'cost', 0);
        u = 'b_f*forest + b_w*water + b_p*paths + b_j*jobs + b_c*cost';
        spec.model.utility = struct('a', u, 'b', u, 'c', u, 'sq', 'asc_sq');
        spec.model.priors = struct('b_f', 0.20, 'b_w', 0.35, 'b_p', 0.30, 'b_j', 0.004, 'b_c', -0.015, 'asc_sq', 0.30);
end
end

function [ok, why] = refRowok(C, Dr)
% Feasibility of tasks as dd_rowok computed it before the tables of dd_domtab:
% partial utilities and levels are compared for every task.
n = size(Dr, 1);
ok = true(n, 1);
why = zeros(n, 1);
for q = 1:numel(C.rejectFun)
    r = logical(C.rejectFun{q}(Dr, C.LV));
    why(ok & r) = 1;
    ok = ok & ~r;
end
for q = 1:numel(C.requireFun)
    r = logical(C.requireFun{q}(Dr, C.LV));
    why(ok & ~r) = 2;
    ok = ok & r;
end
for i = 1:numel(C.dom)
    d = C.dom(i);
    nq = numel(d.ka);
    dl = zeros(n, nq);
    eq = false(n, nq);
    for q = 1:nq
        ua = d.ua{q};
        va = d.va(q);
        if d.ka(q) > 0
            ua = ua(Dr(:, d.ka(q)));
            va = C.LV{d.ka(q)}(Dr(:, d.ka(q)));
        end
        ub = d.ub{q};
        vb = d.vb(q);
        if d.kb(q) > 0
            ub = ub(Dr(:, d.kb(q)));
            vb = C.LV{d.kb(q)}(Dr(:, d.kb(q)));
        end
        dl(:, q) = ua - ub;
        eq(:, q) = va == vb;
    end
    ident = all(eq, 2);
    unknown = any(~eq(:, ~d.comp), 2);
    dc = dl(:, d.comp);
    aDom = all(dc >= -1e-12, 2) & any(dc > 1e-12, 2) & ~unknown;
    bDom = all(dc <= 1e-12, 2) & any(dc < -1e-12, 2) & ~unknown;
    why(ok & (aDom | bDom)) = 3;
    why(ok & ident & ~(aDom | bDom)) = 4;
    ok = ok & ~(aDom | bDom | ident);
end
end

function dup = refDups(C, D)
% Repeated tasks as dd_dups finds them when it compares the tasks themselves.
S = size(D, 1);
dup = false(S, 1);
[~, ia] = unique(D, 'rows', 'stable');
dup(setdiff(1:S, ia)) = true;
for i = 1:numel(C.mirrorPairs)
    Dm = D;
    Dm(:, [C.mirrorPairs(i).ka C.mirrorPairs(i).kb]) = D(:, [C.mirrorPairs(i).kb C.mirrorPairs(i).ka]);
    [tf, loc] = ismember(Dm, D, 'rows');
    dup = dup | (tf & loc < (1:S)');
end
end

function X = refX(Mm, Dr)
% Coded regressors, every term added on its own.
X = zeros(Mm.J, Mm.P, size(Dr, 1));
for t = 1:Mm.T
    v = Mm.tConst(t);
    for f = 1:Mm.tNF(t)
        tab = Mm.tTab{t, f};
        v = v .* tab(Dr(:, Mm.tCol(t, f)));
    end
    X(Mm.tAlt(t), Mm.tPar(t), :) = X(Mm.tAlt(t), Mm.tPar(t), :) + reshape(v, 1, 1, []);
end
end

function [ok, txt] = pinnedSearch(sumGot, evalGot, fGot, sumPin, evalPin, fPin)
% A fixed search against its pinned result: the same search bit for bit, or (on another
% processor or numerical library) another path to the same objective or a design at most 1% worse.
% The same path (checksum of the design and number of evaluations) must also end at the pinned
% objective: the same design with another objective is an error of the criterion, not of the path.
txt = sprintf('%s %d', sumGot, evalGot);
ok = true;
rel = fGot / fPin - 1;
if strcmp(sumGot, sumPin) && evalGot == evalPin
    if ~(abs(rel) <= 1e-9)
        ok = false;
        txt = sprintf('%s (the pinned design and number of evaluations, but the objective %.12g instead of %.12g)', txt, fGot, fPin);
    end
    return
end
if abs(rel) <= 1e-9
    txt = sprintf('%s (not the pinned search %s %d, but its objective: this can happen on another processor or numerical library)', txt, sumPin, evalPin);
elseif rel <= 0.01
    txt = sprintf('%s (the design differs from the pinned one %s %d, objective %.6g against %.6g: this can happen on another processor or numerical library)', ...
        txt, sumPin, evalPin, fGot, fPin);
else
    ok = false;
    txt = sprintf('%s (the design differs from the pinned one %s %d and is worse: objective %.6g against %.6g)', txt, sumPin, evalPin, fGot, fPin);
end
end

function h = levelSum(D)
% Checksum of a matrix of level numbers (order of the elements counts).
h = 7;
for i = 1:numel(D)
    h = mod(h * 1000003 + D(i) + 1, 4294967291);
end
h = sprintf('%08x', h);
end

function r = mxlRest(r)
% A result without the mixed logit check, its remark, and what differs between any two runs (times, options).
r.mxlCheck = [];
r.created = '';
if ~isempty(r.search)
    r.search = rmfield(r.search, {'seconds', 'options', 'schedule'});
end
r.advice = r.advice(~strcmp({r.advice.topic}, 'size') & ~contains({r.advice.text}, 'Mixed logit check'));
end
