function Cs = dd_searchmodel(C, o)
%DD_SEARCHMODEL Version of the compiled specification used inside the search. Internal.
%   The search needs models whose information adds up over choice tasks.
%   mnl and rp models are used as they are. A panel mixed logit (rppanel) is
%   replaced by a surrogate:
%     'laplace'  the Laplace approximation of its information (dd_lapinfo), or
%     'mnl'  the multinomial logit at the prior means of the coefficients
%            (criterion over the means only; for a lognormal coefficient over
%            the mean of the underlying normal, as in the panel model), or
%     'rp'   the cross-sectional mixed logit with the same parameters.
%   The panel model itself is used when the candidate designs are evaluated.

Cs = C;
for m = 1:C.M
    Mm = C.model(m);
    if strcmp(Mm.stat, 'median')
        % The median over a sample of prior draws hangs on the few draws in the
        % middle, and a search lowers it for these draws only. The geometric
        % mean of the middle half of the draws is close to it and much harder
        % to fit to a sample.
        Mm.stat = 'midmean';
        Cs.model(m).stat = 'midmean';
    end
    if ~strcmp(Mm.type, 'rppanel')
        continue
    end
    if strcmp(o.PanelSurrogate, 'laplace')
        Mm.type = 'mnl';                 % task informations are those of a multinomial logit, at draws of the coefficients
        units = 1;
        if strcmp(C.panelUnit, 'block') && C.B > 1
            units = C.B;
        end
        c = [1 1 1/sqrt(3) 1/sqrt(6)];
        Mm.lap = struct('units', units, 'c', reshape(c(Mm.rdist(Mm.ridx)), [], 1), 't', [], 'nOut', 1, ...
            'nIn', o.LaplaceDraws, 'nOutMax', o.PanelBayesDraws);
    elseif strcmp(o.PanelSurrogate, 'rp')
        Mm.type = 'rp';
    else
        Mm.type = 'mnl';
        Mm.eff = Mm.eff(1:Mm.P);
        if ~any(Mm.eff)
            Mm.eff(:) = true;
        end
        Mm.Peff = nnz(Mm.eff);
        Mm.Pt = Mm.P;
        Mm.thNames = Mm.parNames;
        Mm.thBase = Mm.parBase;
        Mm.ridx = zeros(1, 0);
        Mm.Pr = 0;
        Mm.rdist(Mm.rdist ~= 2) = 0;     % lognormal coefficients stay marked for dd_draws (their values) and dd_rowinfo (their parameters)
        Mm.sdist(:) = 0;
        if ~isempty(Mm.pcov)
            % correlated prior: only the means are left. They come first, so
            % their part of the triangular factor is the factor of their block.
            keep = ~Mm.pcov.spread;
            Mm.pcov = struct('names', {Mm.pcov.names(keep)}, 'par', Mm.pcov.par(keep), 'spread', Mm.pcov.spread(keep), ...
                'V', Mm.pcov.V(keep, keep), 'sd', Mm.pcov.sd(keep), 'L', Mm.pcov.L(keep, keep));
            if ~any(keep)
                Mm.pcov = [];
            end
        end
        Mm.xs = Mm.xs(1:Mm.P);
        Mm.isBayes = any(Mm.bdist > 0);
        if ~Mm.isBayes
            Mm.stat = 'fixed';
        end
    end
    Cs.model(m) = Mm;
end
end
