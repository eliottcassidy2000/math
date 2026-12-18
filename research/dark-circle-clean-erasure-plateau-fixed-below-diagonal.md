# The plateau holds at every fixed distance below the diagonal

Fix an integer s≥3 and let t=e−s. For sufficiently large e in terms of s, the exact worst clean parallel finish after e known bank erasures is **e(t+1)**. Every erased matching attains it. This extends the [s=2 plateau](https://github.com/eliottcassidy2000/math/blob/66f80f2f1212681e1f1992faed8769683eb859dd/research/dark-circle-clean-erasures-bipartite-plateau.md). Use a sufficiently large (t+1)-regular first bank of girth greater than 2e+2s and cyclic edge connectivity greater than t+e, as in the previous construction.

Let d=t+1 and a_v be erased degree. A feasible flip has original boundary at most t+e, with a smaller forest shore. That shore has at most two vertices, since 3(t−1)+2>t+e for large e. A singleton is feasible precisely at an erased endpoint and demands t+a_v fresh incidences against the base. Adjacent pairs must cut at least t erased edges and have at most s residual lies; disconnected pairs must cut at least t+2 and have at most s−2 residual lies.

## Singleton ledgers

The erased endpoint forest bipartitions into sides of sizes e−u and e−v, both at most e because each site is covered by an erased cross edge. Write j=u+v; the total extra singleton demand above d at each site is j. Inside a side of size n, take a fresh graph as close as possible to regular of degree min(d,n−1), with at most one missing incidence. This is obtained by a cyclic construction: an even degree uses symmetric shifts, an odd degree adds a matching or a near-perfect matching along the shift of floor(n/2), which was not used. Then add fresh exterior reads up to demand. If j>0 the bound on the total finish is
```
((2e−j)d + D0)/2 + j + 1,
D0 = (e−u)(u−s+2)_+ + (e−v)(v−s+2)_+.
```
Indeed initial missing degree up to the baseline d costs D0 plus at most two parity incidences. Every extra demand above d is supplied outside. These degrees distinguish all pairs of candidates by the endpoint matching argument in the plateau proof.

To compare with ed, put a=s−2≥1. For a side deficit x=0 the contribution to jd−D0 is zero. For 1≤x≤a it equals xd. For x≥a it equals ea+x²−(2a+1)x. For sufficiently large e, both expressions exceed 2x+2 whenever x>0: in the quadratic case use x²−(2a+3)x≥−(2a+3)²/4. Summing over the two sides proves strict inequality below ed for j>0. If j=0 use the exact balanced construction in the prior plateau proof: fresh d-regular graphs on the two sides, or one near-regular graph on each joined by one fresh cross edge when ed is odd. This matches the total-incidence lower bound.

## Ledgers admitting a pair

At least t of the e erasures meet the two sites of any feasible pair, so there are at most e+s+2 erased endpoints. A pair with one nonendpoint must be adjacent, and its other site has erased degree at least t. There is at most one such heavily erased site for large e, since two such sites share at most one erased edge and 2t−1>e. It has at most one live neighbor. A pair of two nonendpoints cannot be feasible. Hence the union U of all varying labels has size m'≤e+s+3. Also m'≥e+1, because e erased edges form a forest.

Query all fresh pairs within U, then supplement each site to degree at least max(t+a_v,t+s+1) against fresh common references, putting a_v=0 for nonendpoints. A difference on one site is either base-versus-singleton or singleton-versus-pair; the latter needs at most t+s+1. A difference on h=2,3,4 sites has Hamming distance at least h(t+s+1)−h(h−1)>2t for large e. Thus these queries decode the full ledger. The initial degree at v is m'−1−g_v≥e−g_v, where g_v is its induced bank degree, so the exterior deficit is at most a_v+1+g_v. Summing gives an overall bound binom(e+s+3,2)+5e+3s+9. This is strictly below ed for large e at fixed s. No worst-case claim is made for s growing with e or for dirty surviving bank reports.
