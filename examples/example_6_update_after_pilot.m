% EXAMPLE_6_UPDATE_AFTER_PILOT  Update a design after a pilot.
%
% The pilot used the design of pilot.json (12 cards in 3 blocks, two
% programmes and the current state, priors from the literature). Its choices
% were analysed with a multinomial logit; pilot_estimates.json holds the
% estimates and their covariance matrix (here from a simulated pilot of 60
% respondents). dce_update writes them into the specification as a Bayesian
% prior, evaluates the cards of the pilot under it, searches a new design
% from these cards and compares the two. Takes about half a minute.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));

% the design that was fielded in the pilot (in a real study: the file that was fielded)
pilot = dce_design(fullfile(here, 'pilot.json'), 'Verbose', 0);

out = dce_update(fullfile(here, 'pilot.json'), fullfile(here, 'pilot_estimates.json'), pilot);

% out.spec is the specification of the main survey: keep it with the design
%   fid = fopen('main_spec.json', 'w'); fprintf(fid, '%s', jsonencode(out.spec, 'PrettyPrint', true)); fclose(fid);
%   dce_export(out.new, 'outputs/main_v1');
% In one call, with all files written:
%   dce_cli('pilot.json', 'outputs/main_v1', 'Update', 'pilot_estimates.json', 'Start', 'outputs/pilot_v1/pilot_design.csv')

% Wider priors (a main survey that may differ from the pilot), or the estimates as fixed priors:
%   out2 = dce_update(fullfile(here, 'pilot.json'), fullfile(here, 'pilot_estimates.json'), pilot, 'SEMultiplier', 2);
%   out3 = dce_update(fullfile(here, 'pilot.json'), fullfile(here, 'pilot_estimates.json'), pilot, 'Priors', 'fixed');

% Estimates of the package DCE (github.com/czaj/DCE) can be passed as they are. Its names are those of
% EstimOpt.NamesA, so a map says which coefficient each one is, and converts units and signs:
%   Results.MNL = MNL(INPUT, Results, EstimOpt, OptimOpt);
%   map = {'asc_sq', 'Status quo', 1; 'b_q', 'Quality', 1; 'b_access', 'Access', 1; 'b_cost', '-Cost (10 EUR)', -0.1};
%   out = dce_update('pilot.json', Results.MNL, 'pilot_design.csv', 'Map', map);
