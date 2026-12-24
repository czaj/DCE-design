function b = dd_meanbeta(Mm, B)
%DD_MEANBETA Means of the coefficients of a model at its priors. Internal.
%   b = DD_MEANBETA(Mm) returns the P-by-1 means of the coefficients. These
%   are the priors Mm.b0, except for lognormal random coefficients: their
%   prior is the mean m of the underlying normal, the coefficient is
%   sign*exp(m + s*z), and its mean is sign*exp(m + s^2/2), with s the prior
%   mean of the spread.
%   b = DD_MEANBETA(Mm, B) does the same for the columns of B (P-by-R prior
%   draws of Mm.b0).
%
%   Used wherever a value of the coefficient itself is needed: the ranking of
%   levels in the dominance check, maxProb, the multinomial-logit surrogate
%   of a panel model, and the information used in blocking.

if nargin < 2
    B = Mm.b0;
end
b = B;
for p = find(Mm.rdist(:)' == 2)
    b(p, :) = Mm.rsign(p) * exp(B(p, :) + Mm.s0(p)^2 / 2);
end
end
