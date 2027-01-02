"""The search for efficient designs (ports of the dd_search family). Work packages M1-S1 to M1-S4.

Modules, each a port of one MATLAB file (see port_notes/search.md):
    model.py        dd_searchmodel   the models as the search sees them
    precheck.py     dd_precheck      stop early when too few tasks are feasible
    initial.py      dd_initial       a random feasible start
    kick.py         dd_kick          random feasible swaps
    candidates.py   dd_candidates    candidate tasks for row exchange
    localsearch.py  dd_localsearch   swaps within columns, level changes
    rowexchange.py  dd_rowexchange   modified Fedorov exchange
    exhaustive.py   dd_exhaustive    all designs of a small problem
    multistart.py   dd_search        starts, rounds, schedules
"""
