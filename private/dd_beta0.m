function b = dd_beta0(Mm, B)
%DD_BETA0 Coefficients of a model at its prior means. Internal.
%   b = DD_BETA0(Mm) returns the P-by-1 coefficients of a respondent in the
%   middle of the distributions. These are the priors Mm.b0, except for
%   lognormal random coefficients: their prior is the mean m of the underlying
%   normal, the coefficient is sign*exp(m + s*z), and at z = 0 it is
%   sign*exp(m), the median of the coefficient.
%   b = DD_BETA0(Mm, B) does the same for the columns of B (P-by-R prior
%   draws of Mm.b0).
%
%   Used wherever one value of a coefficient is needed: the ranking of levels
%   in the dominance check, maxProb, the multinomial-logit surrogate of a
%   panel model, and the information used in blocking. The mean of a lognormal
%   coefficient, sign*exp(m + s^2/2), would be a poor choice: with a wide
%   spread it lies far in the tail (s = 1.5: three times the median), and the
%   choice probabilities computed with it are far more extreme than those of
%   the model.

if nargin < 2
    B = Mm.b0;
end
b = B;
for p = find(Mm.rdist(:)' == 2)
    b(p, :) = Mm.rsign(p) * exp(B(p, :));
end
end
