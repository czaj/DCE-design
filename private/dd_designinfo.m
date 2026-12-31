function [It, how, pdg] = dd_designinfo(C, m, D, y, d, o, rsub)
%DD_DESIGNINFO Fisher information of a whole design for one model. Internal.
%   It is Pt-by-Pt-by-1-by-R (R prior draws): the information from one
%   replication of the design, i.e. S choice observations.
%   mnl, rp:  sum of the task informations.
%   rppanel:  sum over blocks of the information of one respondent who answers
%             that block (C.panelUnit 'block', y gives the blocks), or the
%             information of one respondent who answers every row ('design').
%   rsub (optional) restricts the prior draws that are evaluated.
%   pdg (rppanel only, otherwise []): how the expectation over the coefficients
%   was taken: .integration 'importance' or 'prior', .tasks (most tasks per
%   respondent), and for importance sampling .ess, .noise and .pooled (see
%   dd_panelis; mean, largest and any over blocks and prior draws).

Mm = C.model(m);
how = 'analytical';
pdg = [];
if nargin < 7 || isempty(rsub)
    rsub = 1:d.R;
end
X = dd_X(Mm, D);
if ~strcmp(Mm.type, 'rppanel')
    if numel(rsub) < d.R
        d = subDraws(d, rsub);
    end
    % rows in chunks, so that large designs with many prior draws fit in memory
    n = size(X, 3);
    chunk = max(1, floor(2e7 / (d.R * Mm.Pt^2)));
    It = 0;
    for c0 = 1:chunk:n
        It = It + sum(dd_rowinfo(Mm, X(:, :, c0:min(n, c0 + chunk - 1)), d), 3);
    end
    if strcmp(Mm.type, 'rp')
        how = 'simulated probabilities';
    end
    return
end
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
It = zeros(Mm.Pt, Mm.Pt, 1, numel(rsub));
used = {};
parts = struct('S', {}, 'wy', {}, 'exact', {});
ess = [];
perSet = nan(1, numel(groups));
noise = [];
pooled = false;
Ipool = zeros(Mm.Pt, Mm.Pt, numel(rsub));
for i = 1:numel(rsub)
    for g = 1:numel(groups)
        [Ib, meth, dg] = dd_panelinfo(Mm, X(:, :, groups{g}), d, rsub(i), o.PanelExactMax);
        It(:, :, 1, i) = It(:, :, 1, i) + Ib;
        used{end + 1} = meth; %#ok<AGROW>
        if ~isempty(dg)
            ess(end + 1) = dg.ess; %#ok<AGROW>
            noise(end + 1) = dg.noise; %#ok<AGROW>
            Ipool(:, :, i) = Ipool(:, :, i) + dg.pooled;
            if i == 1 && isfield(dg, 'S')
                perSet(g) = dg.draws;
                parts(end + 1) = struct('S', dg.S, 'wy', dg.wy, 'exact', dg.exact); %#ok<AGROW>
            end
        end
    end
    % The noise-corrected estimate is a difference; if the sum over blocks is
    % not positive definite although the pooled estimate is, use the latter.
    if ~isempty(ess) && ~isfinite(dd_logdet(It(:, :, 1, i), Mm.xs)) && isfinite(dd_logdet(Ipool(:, :, i), Mm.xs))
        It(:, :, 1, i) = Ipool(:, :, i);
        pooled = true;
    end
end
pdg = struct('integration', 'prior', 'tasks', max(cellfun(@numel, groups)), 'ess', NaN, 'noise', NaN, 'pooled', false, 'se', NaN);
if ~isempty(ess)
    pdg.integration = 'importance';
    pdg.drawsPerSetByBlock = perSet;
    pdg.ess = mean(ess);
    pdg.noise = max(noise);
    pdg.pooled = pooled;
    if ~isempty(parts) && ~pooled
        pdg.se = simulationError(It(:, :, 1, 1), Mm, parts);
    end
end
if all(strcmp(used, 'exact'))
    how = 'exact over choice sequences';
elseif all(strcmp(used, 'simulated'))
    how = sprintf('%d simulated respondents', size(d.etaSim, 2));
else
    how = sprintf('exact or %d simulated respondents, by block', size(d.etaSim, 2));
end
end

function se = simulationError(I, Mm, parts)
% Heuristic noise diagnostic for fixed priors, relative to the
% D-error (delta method). parts: for every block the scores of the choice
% sequences from the two sets of draws (S, Pt-by-n-by-2), their weights and
% whether all sequences are listed.
%   Omitted: noise in sequence weights and dependence from reused points.
%   Listed sequences: only the integral over the coefficients is simulated. The
%   two sets of draws of a sequence differ by its simulation error, which
%   enters the information through the cross product of the two scores.
%   Simulated respondents (the same persons answer every block): the D-error
%   is, to first order, a mean over respondents; its standard error follows
%   from their spread, which contains the error of the integral as well.
se = NaN;
G = dd_critgrad(reshape(I, size(I, 1), size(I, 2)), Mm, 'd');
D = dd_crit(I, Mm, 'd');
if isempty(G) || ~isfinite(D)
    return
end
v = 0;
c = [];
for b = 1:numel(parts)
    SA = parts(b).S(:, :, 1);
    SB = parts(b).S(:, :, 2);
    if parts(b).exact
        t = sum((G * ((SA + SB) / 2)) .* (SA - SB), 1);
        v = v + sum(parts(b).wy.^2 .* t.^2);
    else
        cb = sum((G * SA) .* SB, 1);
        if isempty(c)
            c = cb;
        elseif numel(cb) == numel(c)
            c = c + cb;
        else
            v = v + var(cb) / numel(cb);
        end
    end
end
if ~isempty(c)
    v = v + var(c) / numel(c);
end
se = sqrt(v) / D;
end

function d = subDraws(d, rsub)
d.R = numel(rsub);
d.B = d.B(:, rsub);
if ~isempty(d.Sg), d.Sg = d.Sg(:, rsub); end
if ~isempty(d.Beta)
    d.Beta = d.Beta(rsub);
    d.dmu = d.dmu(rsub);
    d.dsig = d.dsig(rsub);
end
end
