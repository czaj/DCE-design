# Porting notes: blocking, full factorial designs, orthogonal designs

Area covered: `dce_block.m`, `test_dce_block.m`, `dce_full.m`, `dce_orthogonal.m`, `private/dd_oa.m`, `private/dd_lincols.m`, `tests/run_tests.m`, and the places where `dce_design.m` calls them.

Source: toolbox version 0.5.0 (`private/dd_version.m:3`), commit `10249d7`. Every reference `file:line` is a line of that commit. Sections 1 to 4 describe MATLAB as it is, with MATLAB's 1-based indices. Section 6 gives the Python side with the conventions of the `dcedesign` package (0-based level and column indices, 1-based labels for people).

How these notes were checked. All files of the area were read line by line. MATLAB was not run. Three things were verified with throwaway numpy transcriptions written from these notes: (a) the balance formulas reproduce the figures that `test_dce_block.m` asserts for the published hotel design (section 7.1 lists the values); (b) the information diagnostics satisfy the assertions of test 4 (shares sum to one, single blocks have rank 6 of 7, unit invariance); (c) the array search of `dd_oa` as described here finds the six arrays of the self-test (`dce_selftest.m:741`) for three seeds of numpy's generator, and the blocking search reaches 88.89% and 100% on the hotel design. Numbers marked "transcription" below come from these runs and should be replaced by MATLAB dumps when those exist.

Contents

1. `dce_block`
2. `test_dce_block.m`
3. `dce_full`
4. `dce_orthogonal` and `dd_oa`
5. MATLAB behaviours to watch
6. Proposed Python API
7. What can be tested exactly against MATLAB
8. Surprises

---

## 1. dce_block

### 1.1 Purpose

`dce_block` assigns the S rows (choice tasks) of a design to B blocks of fixed sizes so that every block shows the levels of every design column as evenly as possible. It works on a plain matrix of level values, knows nothing about the specification, and is used both on its own and by `dce_design`, `dce_full` and `dce_orthogonal`. It can also score an existing blocking without searching (`'Evaluate'`).

The criterion is that of the blocking paper cited at `dce_block.m:12-13` (Bliemer, Hess, Collins and Amaris 2026, ITLS-WP-26-22): the sum over blocks and column groups of the squared coefficient of variation of relative level frequencies, `h^2`, reported as `Psi = (1 - h/hmax) * 100`. The implementation adds four things (`dce_block.m:17-27`):

1. Absent levels have lexicographic priority over `h^2`.
2. The lowest and highest level of chosen numeric columns can be required in every block (`'Extremes'`).
3. Optional MNL information diagnostics, and a choice among near-best blockings by information (`'Info'`, `'Select'`).
4. Swaps that leave the objective unchanged are accepted, and restart solutions are polished by full pairwise sweeps.

### 1.2 Calling forms

```matlab
[y, out] = dce_block(X, B)                        % search
[y, out] = dce_block(X, B, Name, Value, ...)      % search with options
[~, out] = dce_block(X, B, 'Evaluate', y0, ...)   % score blocking y0, nothing is searched
```

- `X`: S-by-K numeric matrix or table, wide format (one column per attribute per alternative, plus scenario variables). Entries are level values or codes; only equality of values matters, except that `'Extremes'` uses their order.
- `B`: numeric scalar integer `>= 2` (validator at `dce_block.m:108`).
- `y`: S-by-1 double with block numbers 1..B.
- `out`: struct of diagnostics (section 1.12).

The arguments go through `inputParser` (`dce_block.m:105-125`) with MATLAB's defaults: option names are not case sensitive, unique prefixes of names are accepted, a struct of options is expanded, and an unknown name is an error. The toolbox itself always passes full names.

### 1.3 Options

| Name | Default | Meaning | Validation |
|---|---|---|---|
| `BlockSizes` | `[]` | 1-by-B block sizes. Default: `floor(S/B)` each, the first `S - B*floor(S/B)` blocks one more (`dce_block.m:150-152`). | Only read when `Evaluate` is empty. Must have B elements, sum to S, all integers `>= 1` (`dce_block.m:155`). |
| `Groups` | `[]` | Column groups whose counts are pooled. Cell array of index vectors, or 1-by-K vector of group ids. Default: every column on its own. | `parseGroups`, `dce_block.m:476-502`, see 1.4. |
| `Names` | `{}` | 1-by-K column names. Default: table variable names, or `X1..XK`. | Number of names must be K (`dce_block.m:471`). |
| `RequireAll` | `true` | Minimise absent levels before `h^2`. | None. |
| `Extremes` | `[]` | Indices of numeric columns whose lowest and highest level must be in every block. | Integers in 1..K (`dce_block.m:171`); the columns must be numeric (`dce_block.m:174`). Duplicates are removed by `unique`. |
| `Restarts` | `[]` | Random starts R. Default 100 if `B <= 4`, 20 if `B <= 20`, else 5 (`dce_block.m:227-231`). | None. `Restarts = 0` crashes later (section 8). |
| `Iterations` | `[]` | Swap proposals I per start. Default `round(100 * max(2000, 10*S) / R)` (`dce_block.m:232`), with R the value actually used. | None. |
| `AcceptEqual` | `true` | Accept swaps that leave the objective unchanged. | None. |
| `Polish` | `[]` | Pairwise sweeps after the random search. Default `S <= 300` (`dce_block.m:233`). | `logical(...)`. |
| `Info` | `[]` | Struct with `X` (S-by-J-by-P coded regressors), `beta` (P-by-1), optional `avail` (S-by-J logical). | `mnlInfo`, `dce_block.m:689-703`. |
| `Select` | `''` | `'balance'` or `'info'`. Default: `'info'` when `Info` is given and identifies the parameters, else `'balance'`. | `lower(strtrim(char(...)))` must be `''`, `'balance'` or `'info'` (`dce_block.m:215-218`). `'info'` without usable `Info` silently becomes `'balance'` (`dce_block.m:222-224`). |
| `Tolerance` | `1` | Percentage points of Psi that may be traded for information with `Select = 'info'`. | None. |
| `Evaluate` | `[]` | S-by-1 existing blocking. Labels are kept as given. | `dce_block.m:141-148`: S elements, integers `>= 1`, largest label equal to B, no empty block. |
| `Seed` | `1` | Seed of a private `mt19937ar` stream. The global generator is not touched. | By `RandStream`. |
| `Verbose` | `true` | Print a summary (section 1.13). | None. |

### 1.4 From X to level indices

`toValues` (`dce_block.m:447-474`) turns `X` into a numeric matrix `V` (S-by-K), names, and a flag `isNum(k)`:

- Table: a numeric or logical variable is taken as `double` and is numeric; any other variable (categorical, cellstr, string) is replaced by codes 1..n in the sorted order of its distinct values (third output of `unique`, `dce_block.m:459`) and is not numeric.
- Matrix: `V = double(X)`, all columns numeric.

Then (`dce_block.m:129-136`): NaN anywhere is an error, `B > S` is an error.

`parseGroups` (`dce_block.m:476-502`) returns a 1-by-K vector `gid`:

- Empty: `gid = 1:K`.
- Cell array: column `c` of cell `m` gets `gid = m`. Indices must be integers in 1..K; a column in two cells is an error; a column repeated inside one cell is not noticed. Columns in no cell get ids `numel(Groups) + 1, + 2, ...`, each a group of its own.
- Vector: must have K entries; ids are renumbered by first appearance (`unique(..., 'stable')`, `dce_block.m:499`).

`makeGrouping(V, gid)` (`dce_block.m:504-541`) builds the grouping struct. Groups are visited in the order in which their id first appears among the columns (`unique(gid, 'stable')`, `dce_block.m:515`), not in the order of the cells. For every group:

- `cols = find(gid == g)`, `lev = unique(values of these columns)'` (sorted ascending, pooled over the columns).
- Fewer than two levels: the columns go to `G.dropped` and the group is skipped (constant columns take no part in anything).
- Otherwise the group gets the next number `m`. `G.Z(:, k)` is the position of `V(:, k)` in `lev` (1..L). If the group has several columns and column `k` shows fewer distinct values than the group has levels, a text goes to `G.warn`: `column %d uses %d of the %d levels of its group`.

Fields: `Z` (S-by-K, 0 in dropped columns), `colGroup` (1-by-K, 0 = dropped), `cols{m}`, `L(m)`, `gsize(m)` (number of columns), `levels{m}`, `dropped`, `warn`, `M`, `Lmax = max([L 1])`, `active = find(colGroup > 0)`.

Three groupings are used:

- `G`: the user's `Groups` (`dce_block.m:162`). Error if `G.M == 0` (`dce_block.m:164`).
- `Gw`: every column on its own, `makeGrouping(V, 1:K)` (`dce_block.m:163`). "Within-alternative" balance.
- `Gs`: the grouping of the search. It is `G`, plus one extra single-column group for every column that is named in `Extremes`, is not constant, and belongs to a group of `G` with more than one column (`dce_block.m:182-187`). The extra groups are appended after the groups of `G` (the columns are duplicated at the end of `V` with new ids), so groups `1..G.M` of `Gs` are those of `G`. They get weight 0 in the balance and exist only so that the lowest and highest level can be required in the column itself and not just somewhere in its pooled group.

`grouped = any(G.gsize > 1)` (`dce_block.m:167`).

### 1.5 Required cells and weights

A cell is a triple (block b, group m, level l). Counts: `C(b, m, l)` = number of pairs (task s in block b, column k of group m) with `Z(s, k) = l` (`countCells`, `dce_block.m:543-551`). For a pooled group the counts add up over its columns, so `sum_l C(b, m, l) = n(b, m) = Sb(b) * gsize(m)`.

`req` (B-by-`Gs.M`-by-`Gs.Lmax` logical, `dce_block.m:188-199`) marks cells that must not be empty. With `n = Sb(b) * Gs.gsize(m)`:

- if `RequireAll` and `m <= G.M` and `n >= L(m)`: all levels `1..L(m)` of the group are required in block b (the block has room for every level);
- if (`m > G.M`, an extra group, or the group contains an `Extremes` column) and `n >= 2`: levels `1` and `L(m)` are required in block b, also when the block has no room for all levels.

`Extremes` is therefore independent of `RequireAll`.

Weights (`dce_block.m:200-202`):

```
w(b, m)     = L(m) / (Sb(b)^2 * gsize(m)^2)      for m <= G.M
w(b, m)     = 0                                  for the extra groups
Wcell(b, m, l) = w(b, m)                         for every l
tol = 1e-9                                       (dce_block.m:203)
```

There are no other weights: all groups count equally, a pooled group counts once.

### 1.6 Criteria and formulas

Balance measure, for a grouping `G` and block vector `y` (`balanceStats`, `dce_block.m:641-659`):

```
h2   = max( sum_b sum_m  L(m) / n(b,m)^2 * sum_l C(b,m,l)^2   -  B * M ,  0 )
h    = sqrt(h2)
hmax = sqrt( B * sum_m (L(m) - 1) )
Psi  = 100 * (1 - h / hmax)
```

Reading: the relative frequency of level l in (b, m) is `R = L * C / n` (1 when the block is balanced); the term of (b, m) is `mean_l (R - 1)^2 = L * sum_l C^2 / n^2 - 1`. The worst case, one level only, gives `L - 1`, hence `hmax`. `Psi = 100` means that every block is a miniature replicate of a level-balanced design.

- `out.Psi`, `out.h`, `out.hmax`: from `G` (`dce_block.m:344, 350-352`).
- `out.PsiWithin`: the same from `Gw` (`dce_block.m:345, 353`).
- All of these are computed from the level indices `Z` of the value matrix `V`, never from coded regressors.

Search objective (lexicographic, `dce_block.m:249-251`):

```
miss = number of cells with req true and C = 0          (C counted under Gs)
h2s  = sum( Wcell .* C.^2 ) - B * G.M                   (same number as h2 of G, extra groups have weight 0)
```

`miss` is minimised first, `h2s` second. `out.absentRequired` is `miss` of the returned blocking (`dce_block.m:356`).

Upper bound on Psi (`psiBound`, `dce_block.m:661-687`). For every group, with `L`, `g = gsize`, `n(b) = Sb(b) * g`, `q(b) = floor(n(b)/L)`, `r(b) = n(b) - q(b)*L`, and `T(l)` = number of occurrences of level l in the group's columns over the whole design:

```
lbInt  = sum_b  L / n(b)^2 * ( r(b) * (q(b)+1)^2 + (L - r(b)) * q(b)^2 )  -  B
lbCont = B * L * sum_l (T(l)/sum(T))^2 - B                  if all n(b) are equal
lbCont = L * sum_l (T(l) - sum(T)/L)^2 / sum_b n(b)^2       otherwise
LB     = sum over groups of max(lbInt, lbCont, 0)
PsiBound = 100 * (1 - sqrt(LB) / sqrt(B * sum_m (L(m) - 1)))
```

`lbInt` is the most even integer split of each block's slots, `lbCont` the best real-valued split of the design's level totals over the blocks. Both relax the problem, so the attainable maximum can be lower. `out.PsiBound` uses `G`, `out.PsiWithinBound` uses `Gw` (`dce_block.m:354-355`). They depend on the design and the block sizes only, not on `y`.

Cramer's V of the block-by-level table of each group of `G` (`dce_block.m:650-658`), `T = C(:, m, 1:L)` (B-by-L), `N = sum(T)`, `E = rowsums * colsums / N`:

```
chi2 = sum over cells with E > 0 of (T - E)^2 / E
V(m) = sqrt( chi2 / (N * (min(B, L) - 1)) )
```

Correlation criterion of the Ngene program, for comparison only (`dce_block.m:414-420`):

```
r(k)      = Pearson correlation between Gw.Z(:, k) and y        for every non-constant column k
corrNgene = sqrt( mean_k r(k)^2 )
```

It uses level indices (ranks of the sorted values), not the values, and the block labels as numbers, so it changes when blocks are relabelled.

`out.designBalanced` (`dce_block.m:422-428`): true if in every non-constant column all levels occur equally often in the whole design.

Absent levels, table `out.absent` (`dce_block.m:379-398`), always within alternatives (`Gw`), whatever `Groups` says. For every non-constant column k (ascending), block b (ascending), level l (ascending) with `C(b, k, l) = 0` there is one row `[b, name of k, level value, avoidable]`. With `large(b) = Sb(b) >= L(k)`:

```
nth       = number of blocks b' <= b that are large and do not show level l
avoidable = large(b)  and  nth > (number of large blocks) - (number of tasks with level l in the design)
```

A level that occurs in T tasks is absent from at least (large blocks - T) of the large blocks, so that many absences, the first ones in block order, are called unavoidable. The number of avoidable rows does not depend on the block labels; which rows carry the flag does.

Extremes, table `out.extremes` (`dce_block.m:400-412`): for every column k of `Extremes` that is not constant, and every block b, one row `[b, name of k, HasLowest, HasHighest]`, where lowest and highest are the smallest and largest value of that column in the design (`Gw.Z == 1`, `Gw.Z == L`).

### 1.7 MNL information diagnostics

`mnlInfo` (`dce_block.m:689-722`), with `Xi = Info.X` (S-by-J-by-P), `beta` (P-by-1), `avail` (S-by-J, default all true):

```
for every task s:   Xs = Xi(s, :, :) as J-by-P
                    v  = Xs * beta
                    e(j) = exp(v(j) - max over available j)   for available j, 0 otherwise
                    pr = e / sum(e)
                    Is(:, :, s) = Xs' * (diag(pr) - pr*pr') * Xs
Ifull = sum_s Is(:, :, s)
xs(p) = largest absolute value of regressor p over all tasks and alternatives; 1 if that is 0
```

`logdetPD(A, xs)` (`dce_block.m:745-756`): `A = (A + A')/2`; if the Cholesky factorisation fails, or `rank(A ./ (xs*xs')) < P`, the result is `-Inf`; otherwise `2 * sum(log(diag(chol(A))))`. The rank is judged on the matrix in units of the regressors so that it does not depend on the units of an attribute.

If `logdetPD(Ifull, xs) == -Inf`, a warning `dce_block:info` is issued and the diagnostics are skipped (`dce_block.m:209-213`).

`infoStats(Is, Ifull, y, B, P, xs)` (`dce_block.m:724-743`), with `I_b = sum of Is over the tasks of block b`:

```
Derror         = exp( -logdetPD(Ifull, xs) / P )            = det(Ifull)^(-1/P)
u              = ones(P)   or   xs*xs'  if rcond(Ifull) <= eps
share(b)       = trace( (Ifull ./ u) \ (I_b ./ u) ) / P     sums to 1 over the blocks
DerrorLOBO(b)  = exp( -logdetPD(Ifull - I_b, xs) / P )      D-error without block b (Inf if not identified)
blockRank(b)   = rank( (I_b + I_b')/2 ./ (xs*xs') )
DerrorBlock(b) = exp( -logdetPD(I_b, xs) / P )              Inf when the block alone does not identify
LOBOratio(b)   = DerrorLOBO(b) / Derror
I              = Ifull
```

The D-error here covers all P columns of `Info.X` and is not the D-error of the result (no excluded parameters, no Bayesian draws, no spreads). In `dce_design` the regressors are those of model 1 and `beta` its prior means (`dd_beta0`), also when model 1 is a mixed logit (`dce_design.m:538-541`).

### 1.8 Algorithm, step by step

Settings (`dce_block.m:227-235`): R restarts, I iterations, `doPolish`. Skipped entirely with `Evaluate` (then `y = y0`, `dce_block.m:237-238`).

```
rs     = RandStream('mt19937ar', 'Seed', Seed)                       (dce_block.m:240)
labels = repelem(1:B, Sb)'                                           block 1 Sb(1) times, block 2 ...
dup    = grouped

for r = 1..R                                                         (dce_block.m:246-279)
    y(randperm(rs, S)) = labels                # random start with exact block sizes
    C = counts under Gs;  h2 = sum(Wcell .* C.^2) - B*G.M;  miss = nnz(req & C == 0)
    best-so-far (by, bh2, bmiss) = (y, h2, miss)
    for it = 1..I
        s1 = randi(rs, S);  b1 = y(s1)
        s2 = randi(rs, S);  while y(s2) == b1:  s2 = randi(rs, S)      # a task of another block
        b2 = y(s2)
        [dm, dh, u, du] = evalSwap(...)        # change of miss and h2 if s1 and s2 exchange blocks
        if u is empty: continue                # the two tasks do not differ in any cell
        accept if   dm < 0
                 or (dm == 0 and dh < -tol)
                 or (AcceptEqual and dm == 0 and abs(dh) <= tol)
        on acceptance: C(u) += du; exchange y(s1), y(s2); h2 += dh; miss += dm
                       if miss < bmiss or (miss == bmiss and h2 < bh2 - tol): remember (y, h2, miss)
    finals(:, r) = by;  fmiss(r) = bmiss;  fh2(r) = bh2
```

Points to keep:

- A move is always an exchange of two tasks of different blocks, so block sizes never change.
- There is no early stop: every restart makes exactly I proposals, also at `miss = 0`, `h2 = 0`.
- With `AcceptEqual` the chain keeps moving on plateaus; what is kept is the first assignment that reached the best value (a tie never replaces it).
- `h2` is updated incrementally inside a restart and recomputed from the counts afterwards (`dce_block.m:295`).

`evalSwap` (`dce_block.m:553-596`). For every active column k of `Gs` in which the two tasks have different level indices `l1`, `l2`, four cells change: `(b1, m, l1)` by -1, `(b1, m, l2)` by +1, `(b2, m, l1)` by +1, `(b2, m, l2)` by -1, with `m = colGroup(k)`. If nothing changes, `u` is empty. With pooled groups (`dup`) the same cell can be touched by several columns, so the changes are summed per cell and cells with net change 0 are dropped (`dce_block.m:577-586`); if none is left, `u` is empty. Then, with `c` the current counts of the touched cells and `cn = c + du`:

```
dh    = sum( Wcell(u) .* (cn.^2 - c.^2) )
dmiss = nnz(req(u) & cn == 0) - nnz(req(u) & c == 0)
```

Polish (`dce_block.m:281-291`, `polishSwaps` at `598-622`). If `doPolish`: when `S <= 60` every restart solution is polished; otherwise the 10 best by `sortrows([fmiss fh2])`. A sweep visits all pairs `s1 < s2` in order (`s1 = 1..S-1`, `s2 = s1+1..S`), skips pairs in the same block, and applies a swap at once if `dm < 0 or (dm == 0 and dh < -tol)` (first improvement, later pairs see the changed assignment). Sweeps repeat until one finds nothing, at most 200. Polish is deterministic and uses no random numbers.

After the search (`dce_block.m:293-300`), for every restart: counts are recomputed, `fh2(r) = max(sum(Wcell .* C.^2) - B*G.M, 0)`, `fmiss(r)` likewise, and the labels are made canonical. `restartPsi = 100 * (1 - sqrt(fh2) / sqrt(B * sum(G.L - 1)))`.

`canonLabels(y, Sb)` (`dce_block.m:624-639`): walking down the rows, a block met for the first time gets the smallest unused label among the labels whose size in `Sb` equals the size of this block. So blocks of equal size are numbered in the order of their first rows, and a block never moves to a label of another size. With `Evaluate` the labels are not touched.

### 1.9 Choice among the restart solutions

`dce_block.m:302-341`.

1. Distinct solutions: `unique(finals', 'rows', 'stable')`, in order of first appearance; `nc` of them. For each: `cMiss`, `cPsi` (from `G`), `cCount` (number of restarts that ended there), `cPsiW` (Psi under `Gw`, by `balanceStats`).
2. `bestMiss = min(cMiss)`; `bestPsi = max(cPsi)` among those with `cMiss == bestMiss`.
3. Pool: solutions with `cMiss == bestMiss` and
   - `Select = 'info'`: `cPsi >= bestPsi - Tolerance - 1e-9`,
   - `Select = 'balance'`: `cPsi >= bestPsi - 1e-9`.
4. If information is available, for every distinct solution: `cWorst = max(LOBOratio)`, `cShareDev = max(abs(share - Sb/S))`. Otherwise both are NaN.
5. Pick:
   - `'info'`: first row of `sortrows([cWorst, -cPsi, -cPsiW])` over the pool: smallest worst leave-one-block-out ratio, then highest Psi, then highest within-alternative Psi;
   - `'balance'`: first row of `sortrows(-cPsiW)` over the pool: highest within-alternative Psi.
   `sortrows` is stable, so remaining ties go to the solution found first.
6. `out.candidates` is a table with variables `Solution` (1..nc, order of first appearance), `Psi`, `PsiWithin`, `AbsentRequired`, `WorstLOBOratio`, `MaxShareDeviation`, `Restarts`, `Chosen`, sorted by `AbsentRequired` ascending, then `Psi` descending (`dce_block.m:337-340`).

`Info` never influences the random search, only this choice. The same seed therefore gives the same candidates with and without `Info`.

### 1.10 Random numbers

One private stream, `RandStream('mt19937ar', 'Seed', Seed)` (`dce_block.m:240`), created only when a search runs. Order of calls:

1. per restart: one `randperm(rs, S)` (`dce_block.m:248`);
2. per iteration: `randi(rs, S)` for `s1`, then `randi(rs, S)` for `s2`, repeated while `s2` is in the block of `s1` (`dce_block.m:254-259`).

Nothing else draws. Polish, the choice among solutions and all diagnostics are deterministic.

### 1.11 Errors and warnings

Order of the checks: argument parsing, names, NaN, `B > S`, `Evaluate` or `BlockSizes`, `Groups`, constant design, `Extremes`, `Info`, `Select`.

| Identifier | Line | Condition | Message |
|---|---|---|---|
| (inputParser) | 108, 124 | `B` not a numeric scalar integer `>= 2`; unknown option; missing value | MATLAB's own identifiers and texts |
| `dce_block:names` | 472 | number of names differs from K | `Names must have one entry per column.` |
| `dce_block:nan` | 131 | NaN in the values | `X contains NaN. Use wide format (one column per attribute per alternative) and drop columns that do not apply.` |
| `dce_block:B` | 135 | `B > S` | `B (%d) exceeds the number of tasks (%d).` (B, S) |
| `dce_block:evaluate` | 143 | wrong length, a label below 1 or not an integer, or largest label not B | `Evaluate must be S-by-1 with labels 1..B.` |
| `dce_block:evaluate` | 147 | a label in 1..B is not used | `Some block in Evaluate is empty.` |
| `dce_block:sizes` | 156 | see 1.3 | `BlockSizes must be B positive integers summing to S.` |
| `dce_block:groups` | 486 | cell form, index outside 1..K or not an integer | `Groups must contain column indices.` |
| `dce_block:groups` | 489 | cell form, a column in two cells | `A column appears in more than one group.` |
| `dce_block:groups` | 497 | vector form, length not K | `A group-id vector must have one entry per column.` |
| `dce_block:constant` | 165 | no group with two or more levels | `All design columns are constant.` |
| `dce_block:extremes` | 172 | index outside 1..K or not an integer | `Extremes must be column indices.` |
| `dce_block:extremes` | 175 | a column of a table that is not numeric | `Extremes columns must be numeric (ordered levels).` |
| `dce_block:info` | 693 | `Info` without field `X` or `beta` | `Info needs fields X (S-by-J-by-P) and beta (P-by-1).` |
| `dce_block:info` | 698 | first dimension of `Info.X` is not S | `Info.X must have one row per task (%d).` (S) |
| `dce_block:info` | 702 | `beta` does not have P elements | `Info.beta must have %d elements.` (P) |
| `dce_block:info` (warning) | 210 | `logdetPD(Ifull) == -Inf` | `The full design does not identify all parameters at these priors; information diagnostics skipped.` |
| `dce_block:select` | 217 | other text | `Select must be 'balance' or 'info'.` |

Note the form of the identifiers: `dce_block:<what>`, not `dce:<area>:<what>` as everywhere else in the toolbox.

### 1.12 The output struct

`dce_block.m:347-439`. "Det." says whether the field is a deterministic function of (X, y, options), so that it can be compared with MATLAB exactly once `y` is given through `Evaluate`.

| Field | Shape, content | Det. |
|---|---|---|
| `y` | S-by-1, labels 1..B | no (search) |
| `blockSizes` | 1-by-B | yes |
| `Psi`, `h`, `hmax` | scalars, grouping `G` | yes |
| `PsiWithin` | scalar, grouping `Gw` | yes |
| `PsiBound`, `PsiWithinBound` | scalars, independent of `y` | yes |
| `absentRequired` | scalar, `nnz(req & C == 0)` under `Gs` | yes |
| `grouping` | struct: `groups` (cell of column index vectors of `G`), `levels` (cell of level vectors), `dropped` (constant columns) | yes |
| `names` | 1-by-K cellstr | yes |
| `levels` | 1-by-K cell: sorted levels of each column, `[]` for a constant column | yes |
| `CramerV` | 1-by-`G.M` | yes |
| `counts` | table, `B * Lw` rows with `Lw = Gw.Lmax`: `Block` (`repelem(1:B, Lw)`), `Level` (index `1..Lw` into `out.levels{k}`, repeated for every block), then one variable per non-constant column with the count, NaN where the column has fewer levels. Variable names: `makeUniqueStrings(makeValidName(names))`, avoiding `Block` and `Level` (`dce_block.m:365-377`) | yes |
| `absent` | table: `Block`, `Column` (name), `Level` (value), `Avoidable` (logical); section 1.6 | yes |
| `extremes` | table: `Block`, `Column`, `HasLowest`, `HasHighest`; zero rows without `Extremes` | yes |
| `corrNgene` | scalar | yes |
| `designBalanced` | logical | yes |
| `info` | `[]`, or struct with `I` (P-by-P), `Derror`, `share`, `DerrorLOBO`, `blockRank`, `DerrorBlock`, `LOBOratio` (each 1-by-B) | yes |
| `candidates` | table of section 1.9; empty table with `Evaluate` | no |
| `search` | struct: `evaluateOnly`, `restarts`, `iterations`, `polish`, `acceptEqual`, `select` (the value used), `tolerance`, `seed`, `restartPsi` (1-by-R, `[]` with `Evaluate`), `groupWarnings` (cellstr `G.warn`), `seconds` | settings yes; `restartPsi`, `seconds` no |

### 1.13 Printed summary

`printSummary` (`dce_block.m:758-802`), only with `Verbose`. Formats, in order (a line in brackets is conditional):

```
\ndce_block: %d tasks, %d columns, %d blocks (sizes %s)                                  S, K, B, sizes separated by blanks
  Evaluating a given blocking (no search)                                               [Evaluate]
  Search: %d restarts x %d swaps, polish %d, seed %d, %.1f s                            [search]
  Block level balance Psi = %.2f%% (pooled groups); within alternatives %.2f%%          [grouped]
  Relaxation bounds: pooled %.2f%%, within %.2f%%                                       [grouped]
  Block level balance Psi = %.2f%% (within alternatives); relaxation bound %.2f%%       [not grouped]
  Note: the design itself is not level balanced, so 100%% is unattainable.              [not designBalanced]
  Absent levels (block x column): %d, of which %d avoidable (room in the block, enough tasks with the level)
  Extremes present in every block: %d of %d checks                                      [extremes has rows]
  Ngene correlation criterion (for comparison): %.3f
  MNL D-error (full design) %.4g; information shares by block: %s                       [info]
  D-error without one block, relative to full: %s                                       [info]
  Distinct restart solutions: %d; at best balance: %d; selected by %s                   [search]
  Warning: %s                                                                           one line per G.warn
```

"At best balance" counts candidates with the fewest absent required cells and Psi within 1e-9 of the best among those.

### 1.14 What the callers do with it: result.blocking and the design table

`dce_block` itself returns only `y` and `out`. The three callers build `result.blocking` (called `bout`) with identical code (`dce_design.m:552-559`, `dce_full.m:114-116`, `dce_orthogonal.m:234-236`):

| Field of `result.blocking` | Source |
|---|---|
| `Psi` | `out.Psi` (default groups, so within alternatives) |
| `PsiBound` | `out.PsiBound` |
| `absentLevels` | `height(out.absent)`, all absent (block, column, level) cells |
| `absentAvoidable` | `nnz(out.absent.Avoidable)` |
| `blockSizes` | `out.blockSizes` |
| `extremeColumns` | `C.colName(lin)`, names of the columns passed as `Extremes` (possibly an empty cell) |
| `extremesOK` | `isempty(out.extremes) or all(HasLowest & HasHighest)` |
| `informationShare` | `out.info.share`, only in `dce_design`; `[]` in `dce_full` and `dce_orthogonal` |
| `leaveOneBlockOut` | `out.info.LOBOratio`, only in `dce_design`; `[]` elsewhere |

`result.blocking` is `[]` when there is one block (and, in `dce_design`, when the option `Block` is false; `dce_design.m:531`). `dce_evaluate` never fills it (`dd_result.m:57`). Readers of the field: `dce_report.m:106-116`, `dce_cli.m:155-157`, `dd_advice.m:361-362` (warning when `absentAvoidable > 0`), `dce_export.m:218`.

The calls:

| Caller | Call | Line |
|---|---|---|
| `dce_design` (`blockDesign`) | `dce_block(V, C.B, 'Names', C.colName, 'Verbose', false, 'Seed', o.Seed, ['Extremes', find(lin),] ['Evaluate', y0,] 'Info', info, 'Restarts', o.BlockRestarts, 'Iterations', max(1000, 20*S))` | `dce_design.m:540-549` |
| `dce_full` | `dce_block(V, C.B, 'Extremes', find(lin), 'Names', C.colName, 'Verbose', false, 'Seed', o.Seed, 'Restarts', min(o.BlockRestarts, 10), 'Iterations', max(1000, 5*S))` | `dce_full.m:111` |
| `dce_orthogonal`, search | `dce_block(V, B, 'Extremes', find(lin), 'Names', C.colName, 'Verbose', false, 'Seed', o.Seed, 'Restarts', o.BlockRestarts, 'Iterations', max(1000, 20*S))` | `dce_orthogonal.m:228` |
| `dce_orthogonal`, diagnostics | `dce_block(V, B, 'Evaluate', y, 'Extremes', find(lin), 'Names', C.colName, 'Verbose', false)` | `dce_orthogonal.m:233` |

In all of them `V(:, k) = C.LV{k}(D(:, k))` (level values), `o.BlockRestarts` defaults to 30 (`dd_options.m:41`), and `lin = dd_lincols(C)`.

In `dce_design` the information is `info.X = permute(dd_X(Mm, D), [3 1 2])` (S-by-J-by-P) and `info.beta = dd_beta0(Mm)` for model 1. Because `Info` is given, `Select` defaults to `'info'` with `Tolerance = 1`: the blocks of an efficient design are not the best-balanced ones found but, among the solutions within one percentage point of the best Psi, those with the smallest worst leave-one-block-out D-error.

The design table. After blocking, every caller sorts the rows by block with a stable sort, `[y, ord] = sort(y); D = D(ord, :)` (`dce_design.m:550-551`, `dce_full.m:112-113`, `dce_orthogonal.m:230-231`), so rows keep their previous order inside a block. `dd_result` then writes `result.design` as a table `Task` (1..S in the sorted order), `Block` (y), and one variable per design column in level values (`dd_result.m:13-14`); `result.levels = D` and `result.blocks = y` (`dd_result.m:24-25`). With one block `y` is all ones.

`dd_lincols(C)` (`private/dd_lincols.m:6-15`) decides which columns are passed as `Extremes`: column k is flagged if in model 1 some factor of some utility term refers to column k with a lookup table equal to the level values themselves (`isequal(Mm.tTab{t, f}, C.LV{k})`, that is, the attribute enters uncoded) and the column has at least three levels. Factors of interaction terms count. Only model 1 is looked at.

---

## 2. test_dce_block.m

A script with local functions (`test_dce_block.m:270-350`). It counts failed checks and ends with `error('test_dce_block:failed', ...)` if any failed (`test_dce_block.m:264-268`). `tests/run_tests.m` adds the toolbox folder to the path, runs `dce_selftest`, then this script.

Data (`test_dce_block.m:15-37`): the hotel design of the blocking paper, 18 tasks. `T2` has 14 columns: task number; four blocking columns N (naive), O (near-orthogonal, from Ngene), B1 (balanced within), B2 (balanced across); then nine design columns in design coding: Purpose, and Price, Stars, Meals, Pool of hotel 1 and of hotel 2. `blk = T2(:, 2:5)`, `X = T2(:, 6:14)`, `names`, and `across = [1 2 3 4 5 2 3 4 5]` (group ids that pool the two hotels).

Helpers:

- `allPartitions(S, B)`: all partitions of 1..S into B unlabelled blocks of equal size, one column per partition (the first remaining task always goes to the next block).
- `refObjective(Xc, y, B, Sb)`: independent `h^2` and number of absent cells. Columns hold levels 1..L, `L = max` of the column. Per column and block: `n` = level counts, `Rr = L*n/Sb(b)`, `h2 += mean((Rr - 1).^2)`; if `Sb(b) >= L`, `miss += nnz(n == 0)`.
- `refMissing(Xc, y, B, gid, ext)`: independent count of required cells that are empty: per block, per group, the pooled levels of the group that do not occur in the block's part of the group (only if that part has at least as many entries as the group has levels); plus, per column in `ext`, whether the column's minimum and maximum are missing from the block.
- `expLL(Xi, b0, b)`: expected log-likelihood at `b` when choices follow the MNL at `b0`.

Tests (every `check` is one assertion):

**Test 1, balance of the paper's blocking columns** (`39-85`), all with `'Evaluate'`:

1. For each of N, O, B1, B2: `abs(Psi - expected) < 0.5` within alternatives, expected `[55 67 88.89 70]`.
2. For N, O, B2: `abs(Psi - expected) < 0.5` with `'Groups', across`, expected `[78 79 . 100]`.
3. B1: `abs(out.h^2 - 5/9) < 1e-12`.
4. N: `abs(corrNgene - 0.221) < 5e-4`. O: `corrNgene < 1e-12`.
5. The six relabellings of N (`pm = perms(1:3)`, `yy = pm(j, blk(:, 1))'`): the smallest `corrNgene` is 0.221 and the largest 0.424 (each within 5e-4), and Psi varies by less than 1e-10.
6. N: exactly 5 distinct columns appear in `out.absent`.
7. O: `out.absent` has a row with `Block == 2`, `Column == 'X6'` (default names), `Level == 0`.

**Test 2, search on the hotel design** (`87-96`), default options (R = 100, I = 2000, polish, seed 1):

1. Within alternatives: `Psi >= 88.888`.
2. Block sizes are `[6 6 6]`.
3. With `'Groups', across`: `Psi > 99.999`.
4. Repeating the first call gives the identical `y`.

**Test 3, exhaustive check** (`98-130`). Configurations (S, B, levels per column): `(12, 3, [2 3 3 4 2 3])`, `(12, 2, [2 3 4 3 2 4 3])`, `(12, 4, [3 2 3 2 3])`; 5775, 462 and 15400 partitions. For seeds 1..3: `rng(100*c + seed, 'twister')`, each column is `repmat((1:L)', S/L, 1)` permuted with `randperm(S)` (global stream). The reference evaluates all partitions with `refObjective`: `psiOpt` from the smallest `h^2`; `mOpt` the smallest number of absent cells; `psiLex` from the smallest `h^2` among partitions with `mOpt` absent cells. Then, with `'Restarts', 50, 'Iterations', 500`:

1. `'RequireAll', false`: `abs(Psi - psiOpt) < 1e-9`.
2. Default: the number of absent cells of the result (by `refObjective`) equals `mOpt` and `abs(Psi - psiLex) < 1e-9`.
3. `Psi` computed from `refObjective` of the returned `y` equals `out.Psi` within 1e-9.

**Test 4, MNL information** (`132-188`). Regressors, 18-by-2-by-7, for hotel j with columns `off = 1 + 4*(j-1)`: price value `[240 180 120]` indexed by the price code, `stars == 1`, `stars == 2`, `meals == 1`, `meals == 2`, `pool == 1`, price times `(Purpose == 1)`. `beta = [-0.02 0.4 0.7 0.3 0.8 0.3 0]'`. Evaluating B1 with this `Info`:

1. `out.info.I` equals minus the numerical Hessian of `expLL` (central differences, step 1e-4): relative error in the matrix 2-norm below 1e-5.
2. `abs(sum(share) - 1) < 1e-10`.
3. All `DerrorBlock` are Inf and all `DerrorLOBO` finite (6 tasks per block, 7 parameters).
4. Units: with regressors 1 and 7 multiplied by `unit` and their coefficients divided by it, for `unit = 1e-8` and `1e8`: `info` is not empty, `blockRank` is identical, `LOBOratio` agrees within 1e-6 relative, and `Derror * unit^(4/7)` agrees within 1e-6 relative.
5. Searches with `Info`: `Tolerance 0`, `Tolerance 2`, and `'Select', 'balance'`. Assert: `max(LOBOratio)` at tolerance 0 `<=` that of balance `+ 1e-12`, and its Psi `>=` that of balance `- 1e-9`.
6. Assert: Psi at tolerance 2 `>=` Psi of test 2 minus 2 (minus 1e-9), and `max(LOBOratio)` at tolerance 2 `<=` that at tolerance 0 `+ 1e-12`.

**Test 5, options** (`190-207`):

1. `'Extremes', [2 6]`: in every block both columns show level 0 and level 2 (checked on `X` directly), and all rows of `out.extremes` have both flags.
2. `'BlockSizes', [7 6 5]`: the block counts are exactly `[7 6 5]`.
3. Table input in which `Purpose` is categorical: Psi equals that of test 2 within 1e-9.

**Test 6, pooled columns, unequal blocks, rare levels** (`209-262`):

1. Eight random designs from `rs6 = RandStream('mt19937ar', 'Seed', 6)`: `Xr = [randi(rs6, 4, 9, 2) randi(rs6, 2, 9, 2)]`, 3 blocks, `'Groups', [1 1 2 2], 'Extremes', [1 2], 'Restarts', 30, 'Iterations', 300`. Assert for all eight: `out.absentRequired == refMissing(...)` of the returned `y`.
2. Same eight: `out.absentRequired` equals the minimum of `refMissing` over all 280 partitions of 9 tasks into 3 blocks.
3. Forty random designs with 7 tasks and columns of 2, 3, 2 levels (skipped when a column does not show all its levels), blocks of 4 and 3: for all 35 ways of choosing the block of 4, `h^2` by `refObjective`; assert that the Psi of the best of them does not exceed `out.PsiBound` (difference below 1e-9).
4. `X = [1 2 2 2 2 3 3 3 2 2 3 3]'`, blocks `repelem((1:3)', 4)`: `out.absent` has 3 rows and the only avoidable one is (block 1, level 3).
5. `X = [1 1 2 2 3 2 2 2 3 3 2 3]'`, blocks of sizes 5, 5, 2: `out.absent` has 2 rows and the only avoidable one is (block 2, level 1).
6. `'Select', 'information'` raises `dce_block:select`.

Notes for the Python tests. Tests 1, 4.1 to 4.4, 6.3 to 6.5 are deterministic and can use the same data. Tests 2, 3, 4.5, 4.6, 5 and 6.1, 6.2 run the search: the assertions hold for any correct search, and tests 3 and 6 carry their own exhaustive reference, so MATLAB is not needed. The random designs of tests 3 and 6 come from MATLAB streams; generate equivalent ones with numpy, or dump the MATLAB ones.

---

## 3. dce_full

### 3.1 Purpose and calling forms

```matlab
result = dce_full(spec)                       % every distinct feasible choice task
result = dce_full(spec, 'Rows', n, ...)       % n of them at random, without replacement
result = dce_full(spec, 'Constraints', false) % the raw full factorial
```

`dce_design` dispatches here when `spec.type` is `'full'` and passes `spec.rows`, if present, as `'Rows'` in front of the other options, so that an explicit `'Rows'` option wins (`dce_design.m:75-81`). Called directly, `dce_full` ignores `spec.rows`.

### 3.2 Options

Own options, matched by `lower(char(name))` and removed from the list (`dce_full.m:31-45`); everything else goes to `dd_options` (evaluation options, `Seed`, `Verbose`, `BlockRestarts`, ...), where an unknown name is `dce:options:unknown`.

| Name | Default | Validation |
|---|---|---|
| `Rows` | `[]` (all tasks) | numeric scalar integer `>= 2`, and not more than the number of distinct feasible tasks (`dce_full.m:75-81`, checked after the enumeration) |
| `Constraints` | `true` | logical or numeric scalar (`dce_full.m:46-49`) |
| `MaxRows` | `20000` | numeric scalar `>= 2` (`dce_full.m:50-52`) |

### 3.3 Steps

1. `spec = dd_readspec(spec)`.
2. First compile, to learn the columns (`dce_full.m:55-57`): `baseSpec(spec, 1e6)` sets `rows = 1e6` and `balance = 'none'` and removes `frequency`, `blocks`, `type`, `start` (`dce_full.m:144-151`). `C0 = dd_compile(...)`, `o = dd_options(C0.spec, ...)`. Constraints (`reject`, `require`, `dominance`, `maxProb`) and the flags `unique`, `mirror` stay in `C0`.
3. `nAll = prod(C0.L)`. More than 5e6 is an error (`dce_full.m:58-61`); the limit is fixed.
4. Enumeration (`dce_full.m:62-67`): `ndgrid` over `1:L(k)` for all K columns, each grid vectorised column-major. Result `D`, `nAll`-by-K, in which **the first design column varies fastest and the last slowest**:

   ```
   row r (0-based), column k (0-based):   D0[r, k] = (r // prod(L[0:k])) % L[k]        (0-based level)
   ```

   Design columns are ordered: scenario variables first, then alternative by alternative, attributes in the order of `spec.attributes` (`dd_compile.m:266-288`). So in a two-alternative design without scenario variables the profile of the first alternative cycles fastest.
5. With `Constraints` (`dce_full.m:69-73`):
   - `D = D(dd_rowok(C0, D), :)`; `nFeas` = rows left. `dd_rowok` applies `reject`, `require`, dominance (dominated or identical alternatives) and `maxProb` (`private/dd_rowok.m`).
   - `D = D(~dd_dups(C0, D), :)`. In a full factorial there are no exact repeats, so this removes mirror images only: for every pair of interchangeable alternatives (`C0.mirrorPairs`, built at `dd_compile.m:1164-1181`: same designed attributes with the same level sets, and a dominance comparison between the two), a task is flagged if the task with the columns of the two alternatives exchanged occurs at an earlier row of the list (`private/dd_dups.m:13-19`). The first copy in enumeration order is kept. For two interchangeable alternatives a and b (a before b in the column order) this keeps the tasks in which the profile index of b is not larger than that of a, where the profile index is the position of an alternative's levels in its own full factorial, first attribute fastest. A task with equal profiles is its own mirror image and is not flagged here (the dominance rule removes it before as "identical alternatives"). Nothing is removed when `spec.unique` or `spec.mirror` is false, or when dominance is off (then there are no mirror pairs).
   Without `Constraints`, `nFeas = nAll` and nothing is filtered.
6. `nDistinct` = rows left.
7. Random fraction (`dce_full.m:75-84`): `rs = RandStream('mt19937ar', 'Seed', mod(o.Seed + 31, 2^32 - 1))`, `D = D(sort(randperm(rs, nDistinct, nRows)), :)`. A subset without replacement, kept in enumeration order. This is the only random number call of `dce_full` itself.
8. `S = size(D, 1)`. Error if `S > MaxRows` or `S < 2` (`dce_full.m:85-92`). The `MaxRows` test comes after the fraction, so it also limits `Rows`.
9. Second compile (`dce_full.m:94-102`): `baseSpec(spec, S)`, plus `blocks = spec.blocks` if that is `> 1`, plus `unique = false` when `Constraints` is false. `C = dd_compile(...)`. This can raise `dce:spec:rows` (too few rows for the parameters) or `dce:spec:blocks`.
10. Blocks, if `C.B > 1` (`dce_full.m:103-117`): `dce_block` as in section 1.14 (at most 10 restarts, `max(1000, 5*S)` iterations, no `Info`, so the choice is by balance), rows sorted by block, `bout` built.
11. `meas = dd_measures(C, D, y, o)`, `result = dd_result(C, D, y, o, meas)` (`dce_full.m:118-119`).
12. `result.spec` is the user's specification with `type = 'full'` and `rows = nRows` if a fraction was drawn, otherwise without `rows`; `result.specHash = dd_spechash(result.spec)`; `result.blocking = bout` (`dce_full.m:120-128`).
13. `result.search` (`dce_full.m:129-137`):

    | Field | Content |
    |---|---|
    | `construction` | without `Rows`: `full factorial: %d possible choice tasks`, and with `Constraints` also `, %d feasible, %d distinct (all used)`; with `Rows`: `random fraction of the full factorial: %d of %d distinct feasible choice tasks (%d possible)` |
    | `possibleTasks` | `nAll` |
    | `feasibleTasks` | `nFeas` |
    | `distinctTasks` | `nDistinct` |
    | `seed` | `o.Seed` |

14. `result.advice = dd_advice(C, result)`; `dce_report(result)` if `o.Verbose >= 1`.

All other result fields are those of `dd_result` (`private/dd_result.m`): `name`, `toolbox`, `created`, `specHash`, `seed`, `design`, `columns`, `levels`, `blocks`, `rows`, `alternatives`, `criterion`, `weights`, `objective`, `models`, `probabilities`, `meanShare`, `utilityBalance`, `maxProbability`, `levelCounts`, `correlations`, `checks`, `sampleSize`, `blocking`, `search`, `advice`, `notes`, `spec`. With `Constraints` false the checks still list the tasks that break the constraints; only the duplicate check is off.

### 3.4 Errors

| Identifier | Line | Condition | Message |
|---|---|---|---|
| `dce:options:type` | 35 | odd number of option arguments | `Options must be name-value pairs.` |
| `dce:options:value` | 47 | `Constraints` not a logical or numeric scalar | `Option Constraints must be true or false.` |
| `dce:options:value` | 51 | `MaxRows` not a numeric scalar `>= 2` | `Option MaxRows must be a number of at least 2.` |
| `dce:full:size` | 60 | `prod(L) > 5e6` | `The full factorial has about 10^%.0f choice tasks; too many to list. Use dce_design for an efficient fraction.` (`log10(nAll)`) |
| `dce:full:rows` | 77 | `Rows` not a numeric scalar integer `>= 2` | `Rows must be an integer of at least 2.` |
| `dce:full:rows` | 80 | `Rows > nDistinct` | `Rows = %d, but only %d distinct feasible choice tasks exist.` |
| `dce:full:size` | 87 | `S > MaxRows` | `The full factorial has %d choice tasks (limit MaxRows = %d). Give 'Rows' for a random fraction, raise 'MaxRows', or use dce_design for an efficient fraction.` |
| `dce:full:size` | 91 | `S < 2` | `Fewer than two feasible choice tasks exist.` |

Plus everything `dd_readspec`, `dd_compile` and `dd_options` raise.

---

## 4. dce_orthogonal and dd_oa

### 4.1 Which constructions are used: none, the arrays are searched

There are no algebraic constructions, no tables of arrays, no families by run size. Every array is found by a randomised column-wise search that minimises the J2 criterion of Xu (2002, Technometrics 44, 356-368), for any number of rows S and any mix of level counts with S a multiple of every level count. Whether an array is found is therefore a matter of the search, not of a rule; `isOA` is established by counting pairs afterwards. The self-test shows that the search finds, with 30 tries, arrays of 8 rows with 2^7, 9 rows with 3^4, 16 rows with 4^5, 12 rows with 2^11, 18 rows with 2 x 3^7, and 36 rows with 3^4 x 2^2 (`dce_selftest.m:739-749`).

### 4.2 dd_oa(S, Lv, tries, rs)

Returns `[A, isOA, maxDev]`: `A` is S-by-K with entries `1..Lv(k)`, every level equally often in every column; `isOA` true if every pair of columns shows every pair of levels equally often; `maxDev` the largest relative deviation of a pair count from its expectation. The stream `rs` is supplied by the caller.

Definitions. For the columns placed so far, with weights `w_k = L_k` (the number of levels of column k):

```
Delta(i, j) = sum_k  L_k * [A(i, k) == A(j, k)]        for rows i ~= j,   Delta(i, i) = 0
J2          = sum_{i<j} Delta(i, j)^2
```

Adding a balanced column `c` with L levels changes J2 by `2 * L * g + constant`, where

```
g(c) = sum_{i<j, c(i) == c(j)} Delta(i, j)
```

so each new column is chosen to minimise `g`. If the new column is orthogonal to every earlier column q, `g` reaches

```
gMin = sum_{q earlier}  L_q * S * (S / (L * L_q) - 1) / 2            (dd_oa.m:34-37)
```

(the number of row pairs that coincide in both columns is `S * (S/(L*L_q) - 1) / 2`, weighted by `L_q`).

Algorithm (`dd_oa.m:15-66`):

```
error if S is not a multiple of every Lv(k)                                   (dd_oa.m:16-18)
order = positions of Lv sorted descending (stable);  Ls = Lv(order)           columns with most levels first
bestDev = Inf
for t = 1..tries                                                              one complete array per try
    A = zeros(S, K);  Delta = zeros(S)
    for c = 1..K
        L = Ls(c);  base = repelem((1:L)', S/L)
        compute gMin from the earlier columns
        for t1 = 1..max(10, 3*tries)                                          candidate columns
            col = base(randperm(rs, S))                                       random balanced column
            [col, g] = improveColumn(col, Delta, L)
            keep the candidate with the smallest g (strictly smaller replaces)
            stop if bestG <= gMin + 1e-9
        A(:, c) = best candidate
        Delta = Delta + L * (bestCol == bestCol');  zero the diagonal
    dev = orthDeviation(A, Ls)
    keep the array with the smallest dev (strictly smaller replaces);  stop if bestDev < 1e-12
A(:, order) = best array                                                      back to the order of Lv
isOA = bestDev < 1e-12;  maxDev = bestDev
```

The first column of an array always takes its first random candidate (`Delta = 0`, `g = 0 = gMin`).

`improveColumn(col, Delta, L)` (`dd_oa.m:68-88`): steepest descent by exchanging two entries of the column, at most `10*S` exchanges.

```
H   = indicator matrix, S-by-L:   H(i, l) = [col(i) == l]
Sm  = Delta * H                    Sm(i, l) = sum_j Delta(i, j) [col(j) == l]
own(i)   = Sm(i, col(i))
M1(i, j) = Sm(i, col(j))
dg(a, b) = M1(a, b) + M1(b, a) - 2*Delta(a, b) - own(a) - own(b)        exact change of g if rows a and b exchange their entries
dg(a, b) = 0 where col(a) == col(b)
[m, ix] = min(dg(:));   if m >= -1e-9: stop;   otherwise exchange col(a), col(b) for (a, b) = ind2sub([S S], ix)
finally  g = sum(Delta(col == col')) / 2
```

All quantities are integers, so the arithmetic is exact and the tolerances are only a safeguard. `dg` is symmetric; `min` returns the first minimum in column-major order.

`orthDeviation(A, Lv)` (`dd_oa.m:90-100`): for every pair of columns a < b, `tab` = contingency table (La-by-Lb), `e = S / (La*Lb)`, `dev = max(dev, max(abs(tab - e)) / e)`. Zero for a single column.

Random numbers of `dd_oa`: only `randperm(rs, S)`, once per candidate column.

Cost: one exchange costs a product of an S-by-S and an S-by-L matrix and a few S-by-S matrices; a size for which no array exists uses the whole budget (`tries` arrays, K columns each, `max(10, 3*tries)` candidates per column, up to `10*S` exchanges each).

### 4.3 dce_orthogonal: options

Own options, matched by `lower(char(name))` (`dce_orthogonal.m:52-69`); the rest goes to `dd_options`.

| Name | Default | Validation |
|---|---|---|
| `Type` | `'simultaneous'` | lower-cased; `'sim'` or `'simultaneous'`, `'seq'` or `'sequential'`; else error (`dce_orthogonal.m:70-76`) |
| `Tries` | `20` | numeric scalar integer `>= 1` (`dce_orthogonal.m:77-81`) |
| `Orders` | `200` | same; row orders tried for the other alternatives (sequential) |
| `MaxRows` | `[]` = `max(4*step, S0)` | if given: numeric scalar `>= S0` (`dce_orthogonal.m:131-136`) |

`dce_design` calls `dce_orthogonal(spec, 'Type', 'simultaneous', ...)` for `spec.type` equal to `'orthogonal'` or `'orthogonal-simultaneous'`, and with `'sequential'` for `'orthogonal-sequential'` (`dce_design.m:82-87`). Options of the caller follow and so win.

### 4.4 Steps

1. `rowsWanted = spec.rows`, or 2 without it (`dce_orthogonal.m:82-85`). `spec.rows` is a lower bound.
2. `C0 = dd_compile(baseSpec(spec, 1e6))` (same `baseSpec` as in `dce_full`, `dce_orthogonal.m:296-303`), `o = dd_options(C0.spec, ...)`.
3. `rs = RandStream('mt19937ar', 'Seed', mod(o.Seed + 53, 2^32 - 1))` (`dce_orthogonal.m:88`).
4. `B = spec.blocks` or 1. `K = C0.K`. `Pmax = max` over models of `Pt`. `minRows = max(rowsWanted, ceil(Pmax / (C0.J - 1)))` (`dce_orthogonal.m:89-95`).
5. Columns of the array (`dce_orthogonal.m:97-120`):
   - Simultaneous: `groups = {1:K}`, `arrayCols = 1:K`: one array holds all design columns.
   - Sequential: one group per alternative that has designed attributes, in order; the scenario columns (`colAlt == 0`) are put in front of the first group. `arrayCols = groups{1}`: the array holds the scenario variables and the attributes of the first such alternative. Every other group must have the same vector of level counts as the attributes of the first (compared in column order; names and level values are not compared), else error.
   - `Lv = C0.L(arrayCols)`.
6. Number of rows (`dce_orthogonal.m:122-136`):

   ```
   step = lcm of all Lv(a) and of all products Lv(a)*Lv(b), a < b
   S0   = ceil(minRows / step) * step
   MaxRows default = max(4*step, S0)
   ```

   The number of blocks does not enter `step`.
7. Search over sizes (`dce_orthogonal.m:137-171`):

   ```
   S = S0
   while S <= maxRows
       if B > 1 and mod(S, B) == 0 and all(mod(S, B*Lv) == 0):
           [A, isOA] = dd_oa(S, [Lv B], tries, rs)          # the block as one more column, with B levels
           if isOA: found, blockInArray = true; stop
       [A, isOA, dev] = dd_oa(S, Lv, tries, rs)
       if isOA: found; stop
       remember the array with the smallest dev so far (strictly smaller replaces)
       S = S + step
   if not found: A = the remembered array, S = its number of rows
   if blockInArray: y = last column of A; A = the other columns
   ```

   If the attempt with the block column fails at some S but the plain array is found at the same S, that S is used and the blocks are made by `dce_block` afterwards; larger sizes are not tried to get the blocks into the array.
8. `D = zeros(S, K); D(:, arrayCols) = A`. `C = dd_compile(evalSpec(spec, S, B))`: `baseSpec` with `rows = S`, plus `blocks = B` if `B > 1` (`dce_orthogonal.m:174-176, 305-310`).
9. Sequential only (`dce_orthogonal.m:178-217`). `own` = the columns of the first alternative without the scenario columns. For `t = 1..Orders`:
   - for every other alternative a: a row order `pr`, and `Dt(:, groups{a}) = A(pr, columns of own)`, assigned by position.
     - Blocks in the array: `to = randperm(rs, B)`; for every block b the rows of block b receive the rows of block `to(b)` in the order `src(randperm(rs, S/B))`. Whole blocks replace whole blocks, so every block stays balanced in every alternative.
     - Otherwise: `pr = randperm(rs, S)`.
   - `bad = nnz(~dd_rowok(C, Dt)) + nnz(dd_dups(C, Dt))`.
   - If model 1 is an MNL: `f` = D-error at the prior means, `dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, Dt), struct('R', 1, 'B', Mm.b0)), 3), Mfix, 'd')` with `Mfix.stat = 'fixed'`; otherwise `f = 0`.
   - `score = [~isfinite(f), bad, f]`, compared lexicographically with the best so far; only a strictly better score replaces it. So: first a design that identifies the model, then few tasks that break the constraints or repeat, then the D-error.
   The first alternative and the scenario columns keep the array's own row order. `nOrders = Orders`.
10. Blocks and evaluation (`dce_orthogonal.m:219-239`): if `B > 1`, compute level values, `lin = dd_lincols(C)`; if the blocks are not in the array, search them with `dce_block`; sort rows by block (stable); evaluate the blocking with `dce_block(..., 'Evaluate', y, ...)`; build `bout`. Blocks from the array keep the labels of the array column. Then `dd_measures`, `dd_result`.
11. `result.spec` = the user's specification with `type` set to `'orthogonal'` or `'orthogonal-sequential'` (its `rows` is not changed), `result.specHash`, `result.blocking`.
12. `within` (`dce_orthogonal.m:247-258`): the largest absolute off-diagonal correlation of `meas.correlations`, over all columns (simultaneous) or within each group (sequential; the first group includes the scenario columns). NaN entries are ignored.
13. `result.search` (`dce_orthogonal.m:259-266`):

    | Field | Content |
    |---|---|
    | `construction` | `%s orthogonal design, %d rows` (type, S), then `; orthogonal array of strength 2 for %d columns (levels %s)` or `; NOT orthogonal: no orthogonal array found up to %d rows, nearest array used` (maxRows) |
    | `type` | `'simultaneous'` or `'sequential'` |
    | `orthogonal` | `found` |
    | `rows` | S |
    | `rowsRequested` | `rowsWanted` (2 when `spec.rows` is absent) |
    | `maxCorrelation` | `within` |
    | `blockInArray` | logical |
    | `ordersTried` | `Orders` for sequential, else 0 |
    | `seed` | `o.Seed` |

14. Notes appended to `result.notes`, in this order (`dce_orthogonal.m:267-289`):
    - if `S ~= rowsWanted` and `spec.rows` was given: `%d rows were asked for; an orthogonal array for these columns needs a multiple of %d rows, and %d %s.` with `is the smallest for which one was found` or `is the size of the nearest array, because none was found`;
    - if not found: `No orthogonal array was found for %d to %d rows; the design is nearly orthogonal (largest correlation between its columns %.3f). More 'Tries' or a larger 'MaxRows' may find one.` (S0, maxRows, within);
    - if sequential: `Sequential: attributes are orthogonal within each alternative (largest correlation %.3f), not between alternatives. The row order of the other alternatives is the best of %d random orders.`;
    - if the blocks are in the array: `The blocks are a column of the orthogonal array: every level appears equally often in every block.`;
    - if constraints are broken: `%d of %d tasks break the constraints of the specification (see checks.violations); an orthogonal design cannot avoid them. dce_design can.`
15. `result.advice = dd_advice(C, result)`; report if `o.Verbose >= 1`.

Random numbers of `dce_orthogonal`, all from the one stream `rs`, in this order: the `dd_oa` calls of step 7 (per size: the attempt with the block column if it applies, then the plain one); then, sequential only, per order and per other alternative the permutations of step 9. The blocking search uses its own stream seeded with `o.Seed`.

### 4.5 Errors

| Identifier | Line | Condition | Message |
|---|---|---|---|
| `dce:options:type` | 58 | odd number of option arguments | `Options must be name-value pairs.` |
| `dce:orthogonal:type` | 75 | unknown `Type` | `Type must be 'simultaneous' or 'sequential'.` |
| `dce:options:value` | 79 | `Tries` or `Orders` not a numeric scalar integer `>= 1` | `Options Tries and Orders must be positive integers.` |
| `dce:orthogonal:type` | 105 | sequential, no alternative with designed attributes | `A sequential orthogonal design needs alternatives with attributes.` |
| `dce:orthogonal:type` | 115 | sequential, level counts differ | `A sequential orthogonal design needs the same numbers of levels in every alternative (alternative %s differs). Use 'Type', 'simultaneous'.` |
| `dce:orthogonal:rows` | 134 | `MaxRows` given and not a numeric scalar `>= S0` | `MaxRows must be a number of at least %d: an orthogonal array for these columns needs a multiple of %d rows, and the design at least %d.` (S0, step, minRows) |
| `dce:orthogonal:rows` | `dd_oa.m:17` | S not a multiple of a level count | `The number of rows (%d) must be a multiple of every number of levels.` Cannot happen through `dce_orthogonal`. |

Examples of the row arithmetic (from the specifications of the self-test): levels `[3 3 2 3 3 2]`, `rows = 12`: step 36, S0 36, default MaxRows 144 (`dce_selftest.m:750-763`, 36 rows found). Sequential, levels `[3 3 2]`: step 18, S0 18 (`dce_selftest.m:764-768`). Levels `[4 2 4 2]`, no rows: step 16, S0 16 (`dce_selftest.m:1185-1193`). Eight columns of 3 levels, `rows = 20`: step 9, S0 27, default MaxRows 36 (`dce_selftest.m:1093-1102`, nothing found with `Tries = 1`).

### 4.6 tests/run_tests.m

Six lines: add the toolbox folder to the path, run `dce_selftest`, run `test_dce_block.m`. The checks of `dce_selftest` that concern this area are at `dce_selftest.m:721-796` (full factorial, arrays, simultaneous and sequential designs, option errors, blocks in the array), `952-971` (sequential with blocks; identification before constraints), `1084-1102` (block diagnostics after the panel stage; notes when no array is found) and `1184-1199` (extremes in the blocks of full and orthogonal designs).

---

## 5. MATLAB behaviours a port must watch in these files

| Behaviour | Where | In numpy |
|---|---|---|
| `ndgrid` and `v(:)`: first variable fastest | `dce_full.m:66-67` | `np.array(np.unravel_index(np.arange(n), L, order='F')).T`, or the formula of section 3.3. `itertools.product` and `np.indices(...).reshape` in C order give the opposite order. |
| Linear index into a 3-D array, column-major: `b + B*(m-1) + B*M*(l-1)` | `dce_block.m:547, 563-566` | index `C[b, m, l]` directly; do not copy the linear formula into a C-ordered array |
| Assignment with repeated indices keeps one write: `C(u) = C(u) + du` needs distinct `u`, hence `unique` + `accumarray` | `dce_block.m:577-586` | `np.add.at(C, idx, d)` adds repeated indices; then no merging is needed (but cells with net change 0 must still not count as "changed" when deciding that a swap does nothing) |
| `reshape` column-major | `dce_block.m:550, 372, 652, 711, 720` | harmless if arrays are built by index; `Xi.reshape(S*J, P)` in C order is fine for a maximum over rows |
| `unique(x)`: sorted; third output = codes | `dce_block.m:170, 459, 518` | `np.unique(x, return_inverse=True)` |
| `unique(x, 'stable')`: order of first appearance | `dce_block.m:499, 515`; `dce_orthogonal.m:103` | `np.unique(..., return_index=True)`, then order by the index |
| `unique(M, 'rows', 'stable')` with first-occurrence index and inverse | `dce_block.m:302` | `np.unique(M, axis=0, return_index=True, return_inverse=True)` sorts the rows; reorder by first index and remap the inverse |
| `ismember(v, lev)` second output = position | `dce_block.m:525` | `np.searchsorted(lev, v)` (lev sorted, every v present) |
| `ismember(Dm, D, 'rows')`: position of the first matching row | `private/dd_dups.m:17` | dictionary from row tuple to first index |
| `sortrows`: ascending, stable, NaN last; with several keys | `dce_block.m:285, 331, 333, 340` | `np.lexsort` (last key is the primary one) or stable `argsort` |
| `sort(Lv, 'descend')` is stable | `dd_oa.m:19` | `np.argsort(-Lv, kind='stable')` |
| `sort(y)` stable | `dce_design.m:550`, `dce_full.m:112`, `dce_orthogonal.m:230` | `np.argsort(y, kind='stable')` |
| `min(x(:))` returns the first minimum, column-major | `dd_oa.m:77` | `dg` is symmetric with integer entries, so `np.argmin(dg)` (row-major) selects the same pair of rows |
| `find(x, 1)`, `find(..., 1, 'first')` | `dce_block.m:633`, `dce_orthogonal.m:209` | `np.flatnonzero(x)[0]` |
| `randperm(rs, n)`, `randperm(rs, n, k)`, `randi(rs, n)` | section 1.10, 3.3, 4.4 | `rng.permutation(n)`, `rng.choice(n, k, replace=False)`, `rng.integers(0, n)`; the streams differ from MATLAB's |
| `accumarray(idx, 1, [n 1])`, 2-D `accumarray([a b], 1, [La Lb])` | `dce_block.m:145, 306, 425, 548, 677`; `dd_oa.m:95` | `np.bincount(idx, minlength=n)`, `np.bincount(a*Lb + b, minlength=La*Lb)` |
| `mod`: sign of the divisor; here only non-negative operands | `dce_full.m:82`, `dce_orthogonal.m:88, 144`, `dd_oa.m:16` | `%`. The modulus of the seeds is `2^32 - 1`, not `2^32`. `Seed` is validated `>= 0` (`dd_options.m:85`), so no negative operand occurs. |
| Implicit expansion: `col == col'` (S-by-S), `col == (1:L)` (S-by-L), `own - own'`, `L ./ (Sb(:).^2 * gsize.^2)` (row divided by an outer product) | `dd_oa.m:50, 71, 75-76, 86`; `dce_block.m:200, 643` | write the broadcasts explicitly: `col[:, None] == col[None, :]`, `L[None, :] / np.outer(Sb**2, gsize**2)` |
| Linear indexing to pick one entry per row: `Sm((1:S)' + (col-1)*S)` | `dd_oa.m:73` | `Sm[np.arange(S), col]` |
| Diagonal by stride: `Delta(1:S+1:end) = 0` | `dd_oa.m:51`, `dce_orthogonal.m:256` | `np.fill_diagonal` |
| `round`: halves away from zero | `dce_block.m:232` | `math.floor(x + 0.5)`; Python's `round` gives 1562 for 1562.5 (R = 128, S <= 200), MATLAB 1563 |
| `rank(A)`: tolerance `max(size(A)) * eps(largest singular value)` | `dce_block.m:739, 751` | `np.linalg.matrix_rank` uses `sigma_max * n * eps`, up to twice as large; use `tol = n * np.spacing(sigma_max)` |
| `rcond(A)`: LAPACK estimate of the reciprocal 1-norm condition | `dce_block.m:732` | `1 / np.linalg.cond(A, 1)` is the exact value, or `scipy.linalg.lapack.dgecon`; only the threshold `eps` matters |
| `chol` returns a flag | `dce_block.m:750` | `np.linalg.cholesky` raises `LinAlgError` |
| `max`, `min` ignore NaN | `dce_orthogonal.m:257` | `np.nanmax` |
| `for k = v` iterates over columns: `v` must be a row | loops at `dce_block.m:288, 360, 381, 402, 515`; the rows are made at `170, 286` | plain loops |
| 1-based level indices, `C.LV{k}(D(:, k))` | `dce_full.m:108`, `dce_orthogonal.m:224`, `dce_design.m:536` | `LV[k][D[:, k]]` with 0-based `D` |
| `0` as "no group" in `colGroup` | `dce_block.m:507, 540` | use `-1` |
| A table with zero rows is `isempty` | `dce_design.m:554` and twins | test the number of rows |

---

## 6. Proposed Python API

Modules:

- `dcedesign/block.py`: public `block`; the grouping, counting, statistics, search and information functions; `blocking_summary` and `block_design` for the three callers.
- `dcedesign/full.py`: public `full`; `full_factorial`.
- `dcedesign/orthogonal.py`: public `orthogonal`; `oa_rows`.
- `dcedesign/_oa.py`: `oa`, `_improve_column`, `_orth_deviation`.
- `lincols` next to the compiled specification (for example `dcedesign/_compile.py`).

```python
# dcedesign/block.py
def block(
    design,                      # result dict, or level values as an array [S, K], or a mapping name -> column [S]
    B: int | None = None,        # number of blocks; for a result dict the default is its spec["blocks"]
    *,
    BlockSizes: Sequence[int] | None = None,
    Groups: Sequence[Sequence[int]] | Sequence[Hashable] | None = None,   # lists of 0-based columns, or K group ids
    Names: Sequence[str] | None = None,
    RequireAll: bool = True,
    Extremes: Sequence[int] = (),          # 0-based column indices
    Restarts: int | None = None,
    Iterations: int | None = None,
    AcceptEqual: bool = True,
    Polish: bool | None = None,
    Info: Mapping[str, np.ndarray] | None = None,   # {"X": [S, J, P], "beta": [P], "avail": [S, J] (optional)}
    Select: str = "",
    Tolerance: float = 1.0,
    Evaluate: Sequence[int] | None = None,          # labels 1..B
    Seed: int = 1,
    Verbose: bool = True,
) -> tuple[np.ndarray, dict]:
    """Returns (y, out): y int [S] with labels 1..B; out with the field names of section 1.12."""
```

Internal pieces (pure functions, each testable on its own):

```python
@dataclass
class Grouping:
    Z: np.ndarray            # int [S, K], level index 0..L-1 in the group's level set; -1 in dropped columns
    colGroup: np.ndarray     # int [K], group of each column, -1 = dropped
    cols: list[np.ndarray]   # per group: 0-based column indices
    L: np.ndarray            # int [M]
    gsize: np.ndarray        # int [M]
    levels: list[np.ndarray] # per group: sorted level values
    dropped: np.ndarray      # int, constant columns
    warn: list[str]
    M: int
    Lmax: int
    active: np.ndarray       # int, non-constant columns

def _to_values(design, Names) -> tuple[np.ndarray, list[str], np.ndarray]: ...      # V [S, K], names, is_num [K]
def _parse_groups(Groups, K: int) -> np.ndarray: ...                                # gid int [K]
def _make_grouping(V: np.ndarray, gid: np.ndarray) -> Grouping: ...
def _count_cells(G: Grouping, y0: np.ndarray, B: int) -> np.ndarray: ...            # int [B, M, Lmax]; y0 = y - 1
def _required_cells(G, Gs, Sb, B, RequireAll, ext_groups) -> np.ndarray: ...        # bool [B, Ms, Lmax]
def _swap_delta(s1, s2, b1, b2, Gs, C, W, req) -> tuple[int, float, list]: ...      # dmiss, dh2, changed cells
def _polish_swaps(y0, Gs, B, W, req, tol=1e-9, max_sweeps=200) -> np.ndarray: ...
def _canon_labels(y0: np.ndarray, Sb: np.ndarray) -> np.ndarray: ...
def _balance_stats(G: Grouping, y0, Sb, B) -> dict: ...                             # h2, h, hmax, Psi, C, V
def _psi_bound(G: Grouping, Sb, B) -> float: ...
def _mnl_info(Info, S: int) -> tuple[np.ndarray, np.ndarray, int, np.ndarray]: ...  # Is [S, P, P], Ifull [P, P], P, xs [P]
def _logdet_pd(A: np.ndarray, xs: np.ndarray) -> float: ...
def _info_stats(Is, Ifull, y0, B, P, xs) -> dict: ...

def blocking_summary(out: dict, extreme_columns: list[str]) -> dict: ...            # the dict of section 1.14
def block_design(C: Compiled, D: np.ndarray, o: dict, *, restarts: int, iterations: int,
                 info: Mapping | None = None, evaluate: np.ndarray | None = None
                 ) -> tuple[np.ndarray, np.ndarray, dict | None]: ...               # D sorted by block, y, result["blocking"]
def lincols(C: Compiled) -> np.ndarray: ...                                         # bool [K]
```

```python
# dcedesign/full.py
def full(spec, *, Rows: int | None = None, Constraints: bool = True, MaxRows: float = 20000, **options) -> dict: ...
def full_factorial(L: Sequence[int]) -> np.ndarray: ...     # int [prod(L), K], 0-based levels, first column fastest

# dcedesign/orthogonal.py
def orthogonal(spec, *, Type: str = "simultaneous", Tries: int = 20, Orders: int = 200,
               MaxRows: float | None = None, **options) -> dict: ...
def oa_rows(Lv: Sequence[int], min_rows: int) -> tuple[int, int]: ...               # step, S0

# dcedesign/_oa.py
def oa(S: int, Lv: Sequence[int], tries: int, rng: np.random.Generator) -> tuple[np.ndarray, bool, float]: ...
    # A int [S, K] with levels 0..Lv[k]-1, isOA, maxDev
```

Conventions used above, to be confirmed by the architect:

- Indices: `Groups`, `Extremes`, `out["grouping"]["groups"]`, `out["grouping"]["dropped"]` are 0-based column indices. `y`, `Evaluate`, the `Block` columns of the tables and `Solution` in `candidates` are 1-based labels. `Level` in `absent` is a level value. `Level` in `counts` is an index into `out["levels"][k]`, proposed 0-based.
- Tables (`counts`, `absent`, `extremes`, `candidates`): the package has no table type; use the same representation as `result["design"]` (a dict from column name to array is the simplest). `counts` is easier to use as an array `[B, number of active columns, Lmax]` with NaN padding; keep the table form for the result and offer the array through `_balance_stats`.
- `Info["X"]` is `[S, J, P]`, which is what the Python `dd_X` returns (`X[n, J, P]`), so the `permute` of `dce_design.m:541` disappears. `Is` is `[S, P, P]`.
- Result of `block` for a result dict: MATLAB has no such form. Proposal: take the level values and names from the result, return `(y, out)` as for a matrix, and leave the result untouched.
- Errors: `DceError('block:select', ...)` gives `dce:block:select`, where MATLAB has `dce_block:select`. The messages can be kept word for word. `B` not an integer `>= 2`, and impossible `Restarts`, `Iterations`, `Tolerance`, `Seed`, should become `dce:block:B` and `dce:options:value` (MATLAB has no identifiers of its own for them).
- Random numbers: `np.random.Generator(np.random.PCG64(seed))` with `seed = Seed` in `block`, `(Seed + 31) % (2**32 - 1)` for the fraction in `full`, `(Seed + 53) % (2**32 - 1)` in `orthogonal`, as in MATLAB, so that the three streams stay distinct. If the search draws its proposals in batches for speed, fix the batch size as a constant of the algorithm: the result for a seed depends on it.
- Speed of the blocking search: the inner loop is scalar work (one proposal touches at most 4 cells per column). A transcription with Python lists and a dict of changed cells ran the default search on the hotel design (100 restarts of 2000 proposals, polish) in about 2 seconds; calling numpy functions inside the loop is much slower.

---

## 7. What can be tested exactly against MATLAB

### 7.1 Exact: deterministic functions

Blocking diagnostics of a fixed design with a fixed block vector. Dump with `[~, o] = dce_block(X, B, 'Evaluate', y, ..., 'Verbose', false)` and compare every deterministic field of section 1.12 (tolerance 1e-12 for the balance figures, about 1e-9 relative for the information figures). Worth dumping:

| Case | Call | What it pins down |
|---|---|---|
| B1 to B4 | hotel design, each of the four blocking columns, default groups | `Psi`, `h`, `hmax`, `PsiBound`, `counts`, `absent`, `CramerV`, `corrNgene`, `designBalanced` |
| B5 to B8 | the same with `'Groups', across` | pooled counts, `PsiWithin` different from `Psi`, `grouping` |
| B9 | hotel, B1 column, `'Extremes', [2 6]` | `extremes`, `absentRequired` |
| B10 | hotel, B1 column, `'Groups', across, 'Extremes', [2 6]` | the extra groups of `Gs` in `absentRequired` |
| B11 | hotel, B1 column, with the `Info` of test 4 | every field of `info` |
| B12 | B11 with the price in units of 1e-8 and 1e8 | the rank rule in units of the regressors, the `rcond` branch |
| B13 | hotel, `y = repelem((1:3)', [7 6 5])` | `blockSizes`, `PsiBound` with unequal blocks (second form of `lbCont`) |
| B14, B15 | the two one-column designs of test 6.4 and 6.5 | `absent.Avoidable` |
| B16 | a design with a constant column and a table with a categorical column | `dropped`, `levels`, codes |
| B17 | `Groups` as cells in an order different from the column order, for example `{[3 4], [1 2]}` | order of the groups |

Values from the transcription, hotel design (to be replaced by the MATLAB dump): Psi within alternatives N 55.0034, O 66.6667, B1 88.8889, B2 69.7745; pooled across hotels N 78.3494, O 79.1667, B1 88.7166, B2 100; `h^2` within 82/9, 5, 5/9, 37/9; `hmax = sqrt(45)`; `corrNgene` 0.2211, 0, 0.0717, 0.2625; `PsiBound` 100 in all cases; absent cells within alternatives 8 (in columns 2, 3, 4, 7, 8), 1, 0, 1. With the `Info` of test 4 and blocking B1: `Derror` 0.0462587, `share` 0.350204, 0.325936, 0.323860, `LOBOratio` 1.985491, 1.730030, 1.644033, `blockRank` 6, 6, 6, `DerrorBlock` Inf.

Full factorial without blocks and without `Rows` (no random numbers):

| Case | Call | Compare |
|---|---|---|
| F1 | three attributes of 2 levels, two alternatives, `dominance = false`, `unique = false` (`dce_selftest.m:303-313`), `'Constraints', false` | `result.levels` (64 rows, exact order), `search` counts |
| F2 | the same with `dominance = 'auto'`, `unique = true` | 18 feasible and 9 distinct by the reference formula of `dce_selftest.m:727-734`; `result.levels` in order |
| F3 | unequal level counts (for example 2, 3, 4), a scenario variable and a `reject` rule | the order with unequal `L`, the filter |
| F4 | three interchangeable alternatives | which mirror images are kept |

`result.levels` is 1-based in MATLAB; subtract 1.

Row arithmetic of orthogonal designs (`step`, `S0`, default `MaxRows`): pure integer arithmetic, the examples of section 4.5 can be asserted without a dump.

`dd_lincols`: dump `find(dd_lincols(dd_compile(spec)))` for a few specifications (a linear cost with 4 levels, a linear attribute with 2 levels, a dummy coded attribute, an attribute that is linear only inside an interaction, a scenario variable).

Pieces that are deterministic but local functions in MATLAB (`canonLabels`, `polishSwaps`, `evalSwap`, `improveColumn`, `orthDeviation`): they cannot be called from outside. Test them in Python by properties instead: the swap delta equals the difference of two full recomputations; a polished blocking admits no improving swap; `_improve_column` returns `g` equal to the recomputed value and never increases it; canonical labels are idempotent and, among blocks of equal size, first rows are in increasing label order (this also holds for every `y` that MATLAB returns from a search, so it can be asserted on dumped `y`).

Evaluation of fixed designs: a design made by MATLAB's `dce_full` with blocks or by `dce_orthogonal` can be dumped (`levels`, `blocks`) and fed to the Python evaluation and to `block(..., Evaluate=...)`; `result.blocking`, `correlations`, `levelCounts` and `search.maxCorrelation` must then agree.

When dumping with `jsonencode`: Inf and NaN become `null`; row and column vectors are not distinguished; a 1-by-1 cell or array loses its brackets; convert tables with `table2struct(t, 'ToScalar', true)`.

### 7.2 Only equivalent in quality

- The block vector `y` of a search, `candidates`, `search.restartPsi`. Assert instead: block sizes; determinism for a seed; Psi and absent cells equal to the exhaustive optimum on the small cases of test 3 and test 6; `Psi >= 88.888` and `> 99.999` on the hotel design; the inequalities of test 4.5 and 4.6; extremes present.
- The random fraction of `full`: assert that the rows are a subset of the distinct feasible tasks, in enumeration order, of the requested size, and identical for the same seed and through `spec.type = 'full'` with `rows` (`dce_selftest.m:735-738`).
- The arrays of `oa` and everything built on them (row orders of sequential designs, D-errors). Assert properties: `isOA`, shape, level balance, correlations below 1e-12, the row counts of section 4.5, `blockInArray` with Psi 100 and equal block sizes, correlations within alternatives for sequential designs, identification for seeds 1 to 5 in the case of `dce_selftest.m:962-971`.
- The "no array found" path. The self-test relies on `Tries = 1` failing for eight 3-level columns (`dce_selftest.m:1093-1102`); with another generator that is not guaranteed. A deterministic alternative: the same specification with `'MaxRows', 9` and `rows` at most 9. Then only 9 rows are tried, and an array with eight 3-level columns cannot exist there (it needs at least 1 + 8*2 = 17 rows).

---

## 8. Surprises

Ambiguities, likely bugs, dead code, and behaviour the port should not copy.

1. **Error identifiers of `dce_block`** are `dce_block:<what>` (`dce_block.m:131-175, 217, 693-702`), unlike the `dce:<area>:<what>` of the rest, and they are missing from the identifier table of `AGENTS.md`. `B` is validated by `inputParser` and gets a MATLAB identifier. Decide on `dce:block:*` in Python and say so in the documentation.
2. **Unvalidated options of `dce_block`**: `Restarts`, `Iterations`, `Tolerance`, `RequireAll`, `AcceptEqual`, `Verbose` (`dce_block.m:227-233`). `Restarts = 0` leaves no solution to choose from and ends in a MATLAB error in the choice (`dce_block.m:302-335`, an empty pool at the latest). Validate in Python.
3. **`Select = 'info'` is the default as soon as `Info` is given** (`dce_block.m:219-221`), and `dce_design` always gives it (`dce_design.m:549`). Blocks of efficient designs may therefore give up to one percentage point of Psi for a better worst leave-one-block-out D-error. `README.md` (paragraph "Blocks") reads as if the best balance were always taken. The port must keep the behaviour; the documentation could say it.
4. **`Select = 'info'` without usable information silently becomes `'balance'`** (`dce_block.m:222-224`). Only `out.search.select` tells. With information that does not identify the parameters there is at least a warning.
5. **Ties among equally balanced solutions are decided by rounding noise.** The pool is formed with a tolerance of 1e-9, but the pick sorts `-cPsiW` (or `[cWorst -cPsi -cPsiW]`) exactly (`dce_block.m:318-335`). Two solutions with the same counts in another arrangement can differ in the last bits of the sum. Python cannot reproduce the pick anyway; compare with a tolerance and then take the solution found first.
6. **Order of pooled groups** follows the first column of each group, not the order of the cells (`dce_block.m:515` with `482-494`). `out.grouping.groups` and `out.CramerV` are in that order.
7. **`BlockSizes` is ignored with `Evaluate`** without a word (`dce_block.m:140-149`).
8. **`out.search.restarts` and `iterations` are filled in evaluation mode** with the defaults of a search that never ran (`dce_block.m:227-233, 436`).
9. **The default number of iterations depends on the restarts**: a caller who sets only `Restarts` changes the iterations per restart (`dce_block.m:232`). Documented, but easy to miss. Also `round` there is MATLAB's (section 5).
10. **`corrNgene` uses level indices, not values, and block labels as numbers** (`dce_block.m:417`). For unevenly spaced levels it is not the correlation of the attribute values.
11. **`dce_block` sees only the values that occur.** A level of the specification that the design never uses is not a level for it: it is neither absent nor part of `L`. For fractions of a full factorial and for constrained designs, Psi and the absent counts refer to the levels present.
12. **Which rows of `out.absent` are "avoidable" depends on the block labels** (`dce_block.m:389-390`): the first unavoidable absences in block order take the unavoidable quota. The count `absentAvoidable` does not depend on labels. A required extreme level that is missing from a block too small for all levels is never flagged avoidable.
13. **Dead or redundant code.** `Gs.warn` repeats the warnings of `G` and is never read (`dce_block.m:186`); `Dbest = D` is never returned because the first order is always accepted (`dce_orthogonal.m:182, 208-213`). The construction of `bout` exists three times (`dce_design.m:552-559`, `dce_full.m:114-116`, `dce_orthogonal.m:234-236`), `baseSpec` twice (`dce_full.m:144-151`, `dce_orthogonal.m:296-303`). Share one function each.
14. **`dce_full` and `dce_orthogonal` ignore the option `Block`** and always block when `spec.blocks > 1` (`dce_full.m:105`, `dce_orthogonal.m:221`; compare `dce_design.m:531`).
15. **`spec.blocks` is used before it is validated** in both functions. `dce_full.m:96` and `dce_orthogonal.m:89-92` read it; the validating compile comes later and only sees it when it is above 1. `blocks = 0` or `0.5` is silently treated as no blocks, where `dce_design` raises `dce:spec:blocks`. In `dce_orthogonal` a non-integer value above 1 can reach `dd_oa` as a number of levels (when S is a multiple of it), and otherwise is refused only after the array search. Validate first in Python.
16. **`dce_full` ignores `spec.rows` when called directly** and uses it only through `dce_design` (`dce_design.m:77-79`, `dce_full.m:145-146`). `SPEC.md` ("Other design types") suggests that `rows` always draws a fraction. Decide on one behaviour for `dcedesign.full`.
17. **Messages of `dce_full` that do not fit every case**: the `MaxRows` error says "The full factorial has %d choice tasks" also when a fraction of that size was asked for (`dce_full.m:86-88`); with `Constraints` false and `Rows`, the text says "distinct feasible" for the raw count (`dce_full.m:135`). The limit of 5e6 tasks is fixed and is checked before the constraints are applied (`dce_full.m:59`); MATLAB holds K grids of that size at once. Python can enumerate in chunks and filter as it goes, but should keep the limit or make it an option on purpose.
18. **Mirror images are found by single exchanges of two alternatives, against the list before removal** (`private/dd_dups.m:13-19`). With three or more interchangeable alternatives and symmetric constraints every task but the first of its family is still removed; with constraints that are not symmetric in the alternatives a permuted repeat can stay when the intermediate exchange is infeasible. This belongs to the notes on constraints; it matters here for `distinctTasks`.
19. **The header of `dce_orthogonal` describes the choice of the row order incompletely** (`dce_orthogonal.m:14-17`): the code first prefers an order that identifies the model (`dce_orthogonal.m:207-208`), and only when model 1 is an MNL. For any other first model `f = 0`, so neither identification nor efficiency is considered, only the number of bad tasks.
20. **`minRows` uses all parameters of the largest model** (`Pt`, `dce_orthogonal.m:94-95`), including the spreads of a mixed logit and parameters that `excludeMode = 'known'` takes as known. The row check of `dd_compile` leaves those out (`dd_compile.m:385-412`), so an orthogonal design can get more rows than the model needs.
21. **No retry to get the blocks into the array.** If the array with the block column is not found at a size but the plain array is, the design stays at that size and is blocked by `dce_block` (`dce_orthogonal.m:142-162`). The failed attempt still consumes random numbers. The block count does not enter `step`.
22. **Sizes at which no array can exist are searched in full** (`dce_orthogonal.m:142-162`, `dd_oa.m:23-61`). A cheap necessary condition, S at least 1 plus the sum of (levels - 1), would save the time, but the fallback of step 7 still needs a nearest array, so the search cannot simply be skipped.
23. **`Tries` has two roles in `dd_oa`**: the number of complete arrays and, times three, the number of candidate columns (`dd_oa.m:23, 38`).
24. **`result.spec.rows` of an orthogonal design keeps the requested number** while `result.rows` holds the actual one (`dce_orthogonal.m:240-245`), and `search.rowsRequested` is 2 when no rows were given (`dce_orthogonal.m:82, 265`). Re-running `result.spec` gives the same design because `rows` is a lower bound, but the two numbers disagree by design.
25. **Sequential designs copy columns by position** (`dce_orthogonal.m:196`): the check compares only the numbers of levels (`dce_orthogonal.m:114`). Alternatives with different attributes that happen to have the same level counts pass. `maxCorrelation` of a sequential design leaves out the correlations between the scenario columns and the other alternatives (`dce_orthogonal.m:249-258`).
26. **`dd_lincols` recognises "linear" by comparing numbers** (`private/dd_lincols.m:11`): a coded attribute whose coded values equal its levels would also be flagged (effects coding of the levels -1, 0, 1 with base -1 is the only realistic case). It looks at model 1 only, so a column that is linear only in a second model is not protected. In the port, carry the coding of each factor in the compiled model and test that.
27. **`dd_oa` raises `dce:orthogonal:rows` with `error` directly** (`dd_oa.m:17`), the same identifier as the `MaxRows` error but another meaning. Unreachable through `dce_orthogonal`; a public Python `oa` should give it its own identifier.
28. **`inputParser` conveniences** (prefixes of option names, options as a struct) work in `dce_block` only; `dce_full` and `dce_orthogonal` match their own option names exactly but without regard to case, and `dd_options` likewise (`dd_options.m:152`). Python keywords are exact; decide once for the package whether names are case sensitive.

Not worked out:

- MATLAB was not run, so every statement about run-time behaviour rests on reading. In particular: `ndgrid` with a single grid vector and a single output returns that vector as a column (needed for a design with one column, `dce_full.m:66`); this is how the function is documented, and the port has no such special case.
- Borderline numerical cases of `chol`, `rank` and `rcond` (section 5) cannot be predicted from the code; the dumps B11 and B12 will show whether the Python thresholds agree.
- How the Python package represents tables and whether `block` should accept a result dict are decisions for the architect (section 6).
