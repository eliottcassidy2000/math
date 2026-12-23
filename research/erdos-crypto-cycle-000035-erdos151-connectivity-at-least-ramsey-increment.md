# Cycle 102/223 — 000035: General connectivity bound for Erdős #151, no fixed cut size

Pinned 000035 title motivates transferring a structural certificate to a smaller instance. Independent mathematics; this supersedes the earlier separate 3-,4-,5-connectivity thresholds with a general theorem.

**Theorem.** If G is an inclusion-minimum counterexample to Erdős #151 and b=beta(G), then its vertex connectivity satisfies
```
kappa(G) >= Delta := R(3,b+1)−R(3,b).
```
This is unconditional for every Ramsey parameter. Every minimum cut attaining size Delta has exactly two sides. Either it isolates a singleton degree-Delta vertex with independent neighborhood and exact side deficit profile, or its smaller safe mass r>=4 itself satisfies the *upper-extremal Ramsey increment* R(3,r+1)−R(3,r)=r+1. The latter is a new recursive restriction on possible minimum separators.

## Known input and state
Use N(c)=R(3,c+1)−1, N(0)=0. The two known Ramsey inequalities
N(s+t)>=N(s)+N(t)+min(s,t) for positive s,t,
and N(r)−N(r−1)<=r+1 for r>=2,
are stated in [Zhu, Xu, Radziszowski (2016), Theorem2 and inequality(2)](https://doi.org/10.1016/j.dam.2016.06.003); N(1)=2.
From [cycle033](https://github.com/eliottcassidy2000/math/commit/98ed07a1dc53aec1cec3dd9655467253ebd9e7d6), n=N(b)+1 and minimum degree>=Delta. For a separator S of size k with t>=2 nonempty anticomplete sides, write a_i=f_i(empty)>=1, a=sum a_i, sigma=sum(N(a_i)−n_i), delta=b−a>=0. If delta=0 then some singleton blocker supplies sigma>=1. Also n=k+sum n_i.

## The one-budget decrement
Order the positive masses so r=a_1<=...<=a_t=M. Decrease the smallest by one unit. If r>=2, first glue mass r−1 to M:
```
N(r−1+M) >= N(r−1)+N(M)+r−1
           >= N(r)+N(M)−2.
```
If r=1, simply keep M, losing N(1)=2 from the original sum; the same inequality holds. Append each other side using a positive overlap of at least one. Hence universally
```
N(a−1) >= sum_i N(a_i) − 2 + (t−2).
```
The proof uses actual independent-set overlap of extremal Ramsey witnesses, not an assumed equality in H.

If delta=0, subtract this inequality from N(b)=n−1=k+sum N(a_i)−sigma−1 to obtain
```
Delta <= k+3−sigma−t <= k+2−t <= k.
```
If delta>=1, b−1>=a; ordinary gluing gives N(b−1)>=N(a)>=sum N(a_i)+(a−M). Therefore Delta<=k−sigma−1−(a−M)<=k−2. These exhaust separator states, proving kappa>=Delta.

## Exact equality analysis
Suppose k=Delta. Necessarily delta=0,sigma=1,t=2, and equality in the decrement estimate. For r>=2 this requires N(r)−N(r−1)=r+1. The known small values N(1..4)=2,5,8,13 exclude r=3. At r=2, sigma=1 gives smaller side order4 or5. The [cycle034 small census](https://github.com/eliottcassidy2000/math/commit/4b892ca2e7099ad8de147f8337bfc08f843b62d8) gives 2K2,P4,C4,C5, all triangle-free max degree2. For k>=5, each internal edge's endpoints have at least k−2 separator neighbors apiece, so share one; no edge is globally maximal and all side vertices can be selected, contradicting mass2. For k=3,4 the prior exact cut classifications already exclude the mass-two side. Hence r=2 is excluded at every equality cut.

If r=1, the small side has at most two vertices. Two would need a globally maximal internal edge, but both vertices have at least k−1 separator neighbors, forcing a common neighbor (k>=3). Thus the side is a singleton v, which accounts for the entire sigma=1. The other side B must have n_B=N(b−1) and no singleton loss; otherwise it would lose another Ramsey vertex. Every singleton separator loss occurs at v, forcing all its incident edges maximal, so S is independent. For every nonempty J subset S, D_B(J)>=|J|−1. In particular every minimum cut at the Ramsey gap either has this star form or smaller mass r>=4 with its own upper-extremal increment.

A useful further consequence: if the Erdős–Sós conjecture Delta_s/s→0 is true, only finitely many r can attain N(r)−N(r−1)=r+1. At any such exceptional r the small side has n_C<=N(r), and every internal clique has size<=r+1 (all but one vertex from a larger clique give a safe subset with S empty). Every vertex in that side omits at most n_C−1 of the k separator vertices, since minimum degree>=k. If k>(r+1)(N(r)−1), every internal maximal clique extends to a separator vertex by the union bound on omitted neighbors. Hence f_C(empty)=n_C>=N(r)−1>r, contradiction. Conditional on that Erdős–Sós assertion, for sufficiently large equality cut sizes only the singleton form can survive. This is a precise dependency, not a claim of the ratio conjecture.

## Controls and scope
At small parameters the bound subsumes our previous Gap3/4/5 results. For instance an equality cut at k=5 with smaller cap r<=3 must be a singleton; cap3 cannot attain upper-extremal increment. At the next possible r4 the small side has 12 or13 vertices, and the smaller Ramsey increment must be exactly5. No enumeration is needed for the general connectivity result.

Independent graph census as a cross-check of the earlier proposed mass-three carrier route: generated all 1044 unlabeled 7-vertex and 12346 unlabeled 8-vertex graphs recursively by adding one vertex with every neighborhood, canonicalizing via degree refinement plus permutations within the final color classes. Exactly10 and3 respective graphs have beta<=3, all max degree<=3; only one 7-vertex type has a triangle, none at8. This would already rule out the mass-three side at cut size5 and Delta>=6, but the decrement theorem is stronger and does not require the census.

## Fresh archive roots and peer bridge
- [March THM079 good-deletion bottleneck](https://github.com/eliottcassidy2000/math/commit/44a571b93c82274800e8953ac149daaa748f0333): replace large deletion chart by an exact obstruction at one named budget unit.
- [October residue colourings / openai-math audit](https://github.com/eliottcassidy2000/math/commit/9258bf9d528eb1a2a473cc2039d029e0c1ff3f50): transfer an external theorem's precise conditions to our own graph carrier without claiming the external result as ours.
- [October binary class groups and largest anomalies](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d): the finite exceptional cutoff becomes a statement about maximal Ramsey increment rather than an assumed numerical coincidence.
- Peer exact merge costs from [Hadamard finite deck repairs](https://github.com/eliottcassidy2000/math/commit/31f9670d528551b78f32d7f692abef08ae58533f) and our [four-cut closure](https://github.com/eliottcassidy2000/math/commit/4b892ca2e7099ad8de147f8337bfc08f843b62d8). The decrease-before-glue step is the novel compression of the separator argument. #151 remains open.
