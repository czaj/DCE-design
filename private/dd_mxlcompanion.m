function [Mm, rule, range] = dd_mxlcompanion(C, spread)
%DD_MXLCOMPANION Panel mixed logit that goes with a multinomial logit. Internal.
%   [Mm, rule, range] = DD_MXLCOMPANION(C, [Rel Abs]) takes the first model of
%   the compiled specification C, a multinomial logit, and returns the compiled
%   panel mixed logit with the same utility functions in which every
%   coefficient that multiplies an attribute (main effects and interactions)
%   is normal with its prior mean as the mean and the spread
%       max(Rel * |prior mean|, Abs / range).
%   range(p) is the difference between the largest and the smallest value of
%   the regressor of coefficient p, as it is coded, over the levels that the
%   specification gives to the alternatives with this coefficient (1 for a
%   dummy coded level; 2 for an effects coded one that is shown together with
%   the base level). Abs / range is the spread that moves utility by Abs over
%   the whole range of the attribute.
%   rule(p) says where the spread comes from:
%       'relative'  Rel * |prior mean|
%       'minimum'   Abs / range
%       'constant'  no spread: the coefficient stands alone in a utility function
%       'known'     no spread: the specification takes the coefficient as known
%   Bayesian priors enter with their means. Every field that the evaluation
%   of a panel model reads is set as dd_compile sets it for the same model
%   written into the specification (the self-test compares the two).

Mm = C.model(1);
P = Mm.P;
constant = ismember(Mm.parBase, Mm.constantNames);
constant = constant(:);
known = false(P, 1);
if strcmp(Mm.exMode, 'known')
    known = ~Mm.eff(1:P);
end
[lo, hi] = dd_regrange(C, Mm, true);
range = hi - lo;
flat = ~(range > 0);                    % the attribute has one level where the coefficient is: take the other alternatives in
if any(flat)
    [lo, hi] = dd_regrange(C, Mm);
    range(flat) = hi(flat) - lo(flat);
    range(~(range > 0)) = 1;
end
rel = spread(1) * abs(Mm.b0);
least = spread(2) ./ range;
sd = max(rel, least);
rule = repmat({'relative'}, P, 1);
rule(least > rel) = {'minimum'};
rule(known) = {'known'};
rule(constant) = {'constant'};
random = ~constant & ~known & sd > 0;
sd(~random) = 0;
range(constant) = NaN;
ridx = find(random);

Mm.type = 'rppanel';
Mm.bdist = zeros(P, 1);
Mm.rdist = double(random);
Mm.rsign = ones(P, 1);
Mm.s0 = sd;
Mm.sdist = zeros(P, 1);
Mm.sa = sd;
Mm.sb = zeros(P, 1);
Mm.ridx = ridx(:)';
Mm.Pr = numel(ridx);
Mm.Pt = P + Mm.Pr;
Mm.thNames = [Mm.parNames cellfun(@(s) ['sd(' s ')'], Mm.parNames(ridx), 'UniformOutput', false)];
Mm.thBase = [Mm.parBase Mm.parBase(ridx)];
Mm.isBayes = false;
Mm.stat = 'fixed';
Mm.pcov = [];
Mm.pcovNote = '';
Mm.crit = 'd';
Mm.lap = [];
Mm.eff = [Mm.eff(1:P); Mm.eff(ridx)];
Mm.Peff = nnz(Mm.eff);
Mm.xs = [Mm.xs(1:P); Mm.xs(ridx)];
end
