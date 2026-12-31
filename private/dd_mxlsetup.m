function K = dd_mxlsetup(C, m, X, blocks, nPer, nDraws, seed, method, nSets)
%DD_MXLSETUP What the simulated likelihood of a mixed logit needs besides the choices. Internal.
%   K = DD_MXLSETUP(C, m, X, blocks, nPer, nDraws, seed, method) prepares the
%   estimation of model m of the compiled specification C by maximum simulated
%   likelihood (dd_mxlloglik, dd_mxlfit) on the choices of respondents who
%   answer a design.
%   X       J-by-P-by-S regressors of the S tasks (dd_X).
%   blocks  S-by-1 block of every task; nPer(b) respondents answer block b.
%   nDraws  quasi-random draws of the random coefficients per respondent.
%   seed, method   as in dd_draws, which makes the draws: the standardised
%           coefficients are built as for the information matrix, so that the
%           estimated model is the model of the toolbox.
%
%   The draws stay the same over the iterations and over the replications.
%   rp (cross-sectional mixed logit): every choice has its own coefficients,
%   so the probability of a choice depends on its task only, and one set of
%   draws serves all choices (K.eta, Pr-by-nDraws).
%   rppanel: the probability of a respondent's whole choice sequence is the
%   integral. Respondents who answer the same block with the same draws share
%   the choice probabilities at every draw, which is what makes the
%   likelihood cheap. With one set of draws for everybody, however, the
%   integration error is the same for all respondents with the same answers,
%   and the estimator converges to a point slightly off the maximum
%   likelihood estimator however many respondents there are. So the
%   respondents of a block are dealt in turn to nSets sets of draws (K.eta is
%   Pr-by-nDraws-by-nSets: consecutive segments of one quasi-random sequence,
%   each well spread on its own and together a finer net), and the errors of
%   the sets average out. Measured on a design of 8 tasks with five random
%   coefficients and 1000 draws: 0.0037 standard errors of one respondent
%   with one set, 0.0007 with eight (times the square root of the number of
%   respondents for a sample). A set costs as much as about 25 respondents,
%   so there is one for every 50 respondents of the largest block, at most 8
%   (nSets overrides this). K.blk(b) holds, for block b, the regressors (X2,
%   rows: tasks within alternatives) and the respondents of every set
%   (members).

Mm = C.model(m);
K = struct('type', Mm.type, 'draws', nDraws, 'sets', 1, 'X', X, 'eta', [], 'blk', []);
Cf = C;
for i = 1:C.M
    Cf.model(i).stat = 'fixed';         % no prior draws: only the standardised coefficients are taken
end
if strcmp(Mm.type, 'rp')
    d = dd_draws(Cf, 1, nDraws, seed, method);
    K.eta = d(m).eta;
    return
end
if nargin < 9 || isempty(nSets)
    nSets = min(8, max(1, floor(max(nPer) / 50)));
end
nSets = min(nSets, max(nPer));
d = dd_draws(Cf, 1, nDraws * nSets, seed, method);
K.eta = reshape(d(m).eta, Mm.Pr, nDraws, nSets);
K.sets = nSets;
[J, P, ~] = size(X);
blk = struct('J', {}, 'T', {}, 'X2', {}, 'sets', {}, 'members', {});
for b = 1:numel(nPer)
    rows = find(blocks == b);
    T = numel(rows);
    nS = min(nSets, nPer(b));
    blk(b) = struct('J', J, 'T', T, 'X2', reshape(permute(X(:, :, rows), [3 1 2]), T * J, P), 'sets', nS, ...
        'members', {arrayfun(@(s) s:nSets:nPer(b), 1:nS, 'UniformOutput', false)});
end
K.blk = blk;
end
