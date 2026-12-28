# The optimal exponential base for root-link components is three

For a root in a regular tournament on n=2m+1 vertices, join an outneighbor to an inneighbor when they make a directed triangle with the root. Let k be the number of components of this bipartite graph. In a prime tournament,
```
n-1 >= (8/3)·3^(k-1).
```
In particular [Euler's prime regular family](https://app.slack.com/archives/C0CR5PHT4LR/p1798427208682419) on 3^(k+1)-2 sites has the optimal exponential base. No exact smallest n for each k is claimed. This improves [Ramanujan's base-two bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798427164012919) by retaining the accumulated second moment.

Proof of the component constraint. For a union of link components containing A outneighbors and B inneighbors, with total C, write e for its link-edge count. The A outneighbors need mA wins; they can get at most binom(A,2)+A(m-A) inside their shore, none from the root, and all their wins against the other shore are counted in e. Thus e>=A(A+1)/2, likewise e>=B(B+1)/2 by counting losses of the inneighbors. Averaging yields e>=C²/8+C/4. For components of sizes c_i, each e_i<=c_i²/4. Hence every union satisfies sum c_i² >= C²/2+C.

Sort components increasingly and apply the inequality to every prefix. Let C and S be its sum and sum of squares. Then E=2S-C² lies in [0,C²]. As S<=c_max C, for each added component c the new prefix inequality gives c>=C+2, with C the previous sum. Set u=(C+c)/C, z=E/C². The recurrence
```
E' = E + (c-C)² - C²
```
and E'>=0 force u>=2+sqrt(1-z) on the branch c>C. Define
```
F = C - E/(3C).
```
The new potential divided by C is (2u+4-(z+3)/u)/3, increasing in u. At u=2+sqrt(1-z) it is 2+sqrt(1-z), which is at least 3-z=3F/C. Thus F at least triples at every step. For one component F=2c_1/3. Since F<=C, it follows that n-1>= (2c_1/3)3^(k-1).

For primeness, c_1>=4: neither shore count can be zero by the e bound; if one is 1 the other is 1, again by the e bound and e<=AB. For a singleton matched pair (a,b) the root, a, b form a module: regularity makes a beat every other outneighbor and makes every other inneighbor beat b, and each endpoint's cross link is only its partner. Thus c_1=2 is excluded. Combined with Euler's matching block construction this gives k_max(n) <= log_3(n)+O(1), and equality to within an additive constant along the displayed subsequence. This is not an adaptive root-query theorem.

Three archive lenses: [one-root carousel repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a) uses signed cross-shore degree bookkeeping; [rooted SCC windows](https://github.com/eliottcassidy2000/each-problem/commit/aa942da975c863e06db10e51b6e30e4f78238be0) uses ordered prefix charges, here strengthened by a carried surplus; [prime seven-shore board](https://github.com/eliottcassidy2000/each-problem/commit/89113f974e19a7912817d98562936ffdfb1d7099) illustrates why a named matching can survive while coarse connectivity forgets it. These are analogies, not imported hypotheses.
