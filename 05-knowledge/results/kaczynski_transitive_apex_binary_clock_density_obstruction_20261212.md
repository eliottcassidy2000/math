# A one-apex binary clock misses a fixed fraction of odd Hamilton counts

A natural Chan–Pak family takes an arbitrary transitive tournament and adds a single apex. This family has a simple binary transfer, yet **it can realize at most a log 2 fraction of the odd integers asymptotically**. This is a restriction on a proposed construction, not on Hamilton counts in unrestricted tournaments.

## Exact binary read

Order the old vertices 1,...,n and let x_j=1 when the apex beats j. Use the [directed endpoint seam](./kaczynski_marked_apex_metagraph_path_cover_recursion_20261212.md). A transitive subtournament has just one Hamilton ordering. Hence for a two-path seam ending at u and starting at v:
- If u<v, the count Gamma_uv is one when v=u+1, and zero otherwise. A vertex strictly between u and v could go on neither side.
- If u>v, the count is 2^(u−v−1), one independent allocation for each vertex strictly between v and u.

Let f be the number of adjacent falls 10 in the binary word. The apex endpoint terms plus the contributions from adjacent rises telescope to 1+f. Consequently the count is exactly
```
H(x) = 1 + f(x) + sum_(j<i, x_j=1,x_i=0) 2^(i−j−1).
```
The last sum is an inversion read with the distance retained, not a bare count of outneighbors. It is congruent to f modulo 2. In prefix form put P=the current binary prefix integer and h=(H−1)/2. Appending a 1 makes P->2P+1 and leaves h unchanged; appending a 0 makes P->2P and adds ceil(P/2) to h. Thus the same two affine digit updates familiar from marked Collatz charts carry an exact positive Hamilton cost on one branch. This is not a Collatz trajectory.

Leading zeroes and trailing ones can be stripped at no cost. Except for H=1, work with canonical binary words starting in 1 and ending in 0. Complement-reversal preserves both the weighted inversions and the falls. The formula also gives the exact maximum on words of length n:
```
2^n − 2^floor(n/2) − 2^ceil(n/2) + 3.
```
Indeed any adjacent swap 01->10 increases the inversion sum by at least one, and doubles all contributions from earlier ones to the moved zero and from the moved one to later zeroes. It changes f by 1−L−R, where L is one if the previous bit is 1 and R is one if the next bit is 0. The doubled terms include at least L+R units, so H strictly increases. At a fixed number of ones the maximum is therefore the one block followed by the zero block. For lengths a,b of the two blocks the weighted inversion sum is (2^a−1)(2^b−1); balance a,b to maximize it.

## Product law for the leading and trailing addresses

For uniformly chosen canonical words of length n set
```
U_n = sum_j x_j 2^(-j),
V_n = sum_i (1−x_i) 2^(i−n−1).
```
The same numerator factors across the two endpoints except for the reversed-order terms:
```
H(x)/2^n = U_n V_n + O(n 2^(-n)).
```
To see it, multiply the two sums; terms i>j reproduce the weighted inversions and terms i≤j contribute O(n 2^(-n)). The omitted additive falls and endpoint term obey the same bound.

Keep the first floor(n/2) digits in U_n and the last floor(n/2) in V_n. These halves are independent and each begins with 1 in its own read direction. Add independent continuous tails to couple them to independent U,V uniform on [1/2,1], with errors O(2^(-n/2)). The product distribution F(t)=P(UV≤t) is Lipschitz and explicitly
```
F(t)=0                             for t≤1/4;
F(t)=4t log(4t)−4t+1                for 1/4≤t≤1/2;
F(t)=4t(1−log t)−3                  for 1/2≤t≤1;
F(t)=1                             for t≥1.
```
Thus the number of canonical length-n words with H≤X is 2^(n−2) F(X/2^n)+O(2^(n/2)), uniformly in X.

## The dyadic scales cancel exactly at the level of representation density

Write X=2^N rho with 1≤rho<2. For n>N+2 there is no qualifying canonical word, because the first and last digits alone contribute 2^(n−2). The combined main term through length N is 2^(N−1)−1. Lengths N+1 and N+2 add 2^(N−1)F(rho/2) and 2^N F(rho/4). The exact identity
```
1+F(rho/2)+2F(rho/4)=2 rho log 2
```
cancels the changing dyadic phase. Therefore there are X log 2+O(sqrt(X)) canonical nontrivial representations through X. The number of fixed words under complement-reversal is O(sqrt(X)): a fixed word has even length and is determined by its first half. All other such words occur in equal-count pairs. Hence the number of **distinct** Hamilton values through X satisfies
```
# distinct values ≤ (log 2)/2 · X + O(sqrt(X)).
```
There are X/2+O(1) odd integers through X. Thus at least a fraction 1−log 2−o(1) is absent from this entire one-apex family, even allowing the core order to vary. A second mixed seam is not just an optimization of the one-apex construction: it is necessary to escape a positive-density obstruction.

Archive routes: [the non-backtracking Berggren branch ledger](https://github.com/eliottcassidy2000/math/blob/4950589d056a64f8807774cf7da893dcafcd63a0/05-knowledge/results/berggren_nonbacktracking_branch_character_sieve_levels_20261026.md) suggested keeping the branch cost before summing; [the Chan–Pak exponent-dimension ledger](https://github.com/eliottcassidy2000/math/blob/395537b8edc50a89a42bb7742e61c20828620ab3/05-knowledge/results/chanpak_exponent_dimension_20261117/README.md) separates counts of encodings and realized endpoints; [the octave parity-break process](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) suggested summing the two moving dyadic boundary levels together instead of assuming uniformity at one fixed length.
