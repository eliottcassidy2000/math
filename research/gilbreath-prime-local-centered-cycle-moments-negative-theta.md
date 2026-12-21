# Centered prime-local moments: all-order bridge cancellation and a negative actual theta interaction

This extends [Shannon's shortest-cycle correlation theorem](https://github.com/eliottcassidy2000/math/blob/82f913c37902b653b2535ff2fa6f74be5311ea89/research/shannon-prime-safe-additive-chart-shortest-cycle-correlation.md) using [the nine actual fixed-phase crown blocks](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md). The positive shortest-cycle gain is only the first tier. There is a negative genuinely mixed interaction on a seven-edge subgraph of the very same actual board.

## 1. Exact centered bridge filter

Let G be an oriented bipartite phase graph, uniform vertex phases mod p (a gauge fixed or averaged out), f_e=1[edge phase avoids S_e], s_e=|S_e|, and p large enough that residues are distinct within each forbidden set. Define the centered, normalized read
```
h_e=f_e/(1−s_e/p)−1.
```
Every individual mean is zero. The exact relative additive safety is
```
R_G=A_G/I_G = E prod_e (1+h_e)
            = 1 + Σ_{nonempty F⊂E} μ_F,
μ_F=E prod_{e∈F} h_e.
```
If F has a bridge, μ_F=0 **exactly**, at all applicable primes. Indeed cut the bridge and uniformly translate one component: all other h factors stay fixed, while the bridge factor averages to zero. If F has disconnected components, or blocks joined at articulation vertices, its moment factors across those independent pieces (fix a gauge at the shared articulation). Thus the exact normalized correlation factors by graph blocks, not by pair counts or by all edges. Forest attachments contribute nothing even at finite p.

For a bridgeless F, let r(F) be its incidence rank, β(F)=|F|−r(F), and N_T the number of cycle-compatible forbidden assignments on each T⊂F. Expanding the centered reads gives
```
μ_F = [(-1)^|F| / prod_{e∈F}(1−s_e/p)]
      Σ_{T⊂F} (-1)^(|F|−|T|) N_T
                   prod_{e∈F\T} s_e · p^(−|F|+β(T)).
```
The compatibility counts may be taken over the integers once p is beyond the fixed offset bounds. Deleting any edge from F reduces β by one because every edge lies on a cycle; further deletions cannot raise β. Hence the unique leading term is
```
μ_F = (−1)^|F| N_F p^(−r(F)) + O(p^(−r(F)−1)).
```
This is the all-order version of the positive shortest-cycle law. A bridgeless set with odd edge count contributes negatively. The sign is not captured by the unoriented Gram, a pairwise test or a list of cycle lengths alone.

## 2. Exact next relative coefficient

Let g be girth of a fixed simple bipartite graph. The coefficient of p^(−g) in R_G after the leading shortest-cycle term at p^(−(g−1)) is
```
Σ_(g-cycles C) [N_C Σ_{e∈C} s_e − prod_{e∈C} s_e]
+ 1[g=4] Σ_(K2,3 subgraphs T) N_T.
```
To see this, a shortest cycle moment is exactly (N_C p^(−(g−1))−prod s_e p^(−g))/prod(1−s_e/p); expand the denominator. No odd cycle exists. A bridgeless bicyclic subgraph of rank g can only occur for g=4 and must be K2,3: in general a theta of girth g has at least 3g/2 edges and rank at least 3g/2−2; two cycles meeting at most at one vertex have even larger rank. A bridgeless connected bicyclic subgraph is a theta or two cycles meeting at one vertex after suppressing degree-two vertices, and every higher cycle-rank subgraph contains one. For g≥6 this minimum exceeds g. For g=4, the only new rank4 simple bipartite bridgeless set is K2,3 (five vertices, six edges); disconnected cyclic components have rank≥6. The sign is positive for this six-edge theta.

For Shannon's actual K2,3 theta this gives the exact next coefficient:
```
44·1044 − 3·11^4 + 1651 = 3664.
R=1+1044/p^3+3664/p^4+O(p^-5).
```
For the original hexagon:
```
66·24925−11^6 = −126511.
R=1+24925/p^5−126511/p^6+O(p^-7).
```
These are relative safety corrections, not probabilities of prime tuples.

## 3. Three actual negative seven-edge thetas

Take the original six accepted corners (C6). Add any one of the three actual rejected corners as the edge between opposite vertices. In each case the seven edges are a theta with internally disjoint path lengths 1,3,3; each edge is a verified consecutive-prime block in phase271. The extra edge is rejected by the fourth-row integer test, not by primality.

Let C1,C2 be its four-cycles and C3 its six-cycle. The only nonempty bridgeless edge sets are these three cycles and the full theta T. Therefore, exactly
```
R_T = 1+μ_C1+μ_C2+μ_C3+μ_T.
```
The products of two cycle moments have exponent strictly higher than r(T)=5: the sum of their ranks exceeds r(T) by the length of the common path. Hence
```
R_T − R_C1 R_C2 R_C3 = −N_T/p^5 + O(p^-6).
```
All three cycle factors have positive leading correlation, but their product **overestimates the actual joint normalized probability** for every sufficiently large prime. This is a concrete three-cycle interaction that cannot be inferred from the positive pairwise loop evidence.

The exact integer convolutions give
```
added 3263633436: N_T=10699, two 4-cycle Ns=335,350, six-cycle N=24925
added 3245615436: N_T=10381, two 4-cycle Ns=330,346, six-cycle N=24925
added 3623453436: N_T=10333, two 4-cycle Ns=333,341, six-cycle N=24925
```
For the full theta, compute the signed sum distribution along each three-edge path and multiply their values at the forbidden offsets of the direct chord. In each case the coefficient is nonzero and negative. The strongest of the three at this order is 3263633436, with missing joint probability 10699/p^5. This is a marked-cycle negative-interaction example on actual prime blocks, without any independence assumption for actual primes.

## Replay

```js
const P=["3263","3245","3623"],S=["453436","615436","633436"],edges=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let w=P[i]+S[j],z=(+w[2]-+w[5]+30)%3,A=[0];
 for(let x of w)A.push(A.at(-1)+2*+x);edges.push({i,j,w,z,A});
}
function hist(path){let h=new Map([[0,1]]);
 for(let k=0;k<path.length;k++){let e=path[k],s=k%2?-1:1,n=new Map();
  for(let [x,v] of h)for(let a of e.A)n.set(x+s*a,(n.get(x+s*a)||0)+v);h=n;
 }return h;
}
const expected=[10699,10381,10333];let t=0;
for(let c of edges.filter(e=>!e.z)){
 let i=c.i,j=c.j,paths=[];
 for(let k=0;k<3;k++)if(k!==j)for(let l=0;l<3;l++)if(l!==i){
  let E=[edges.find(e=>e.i===i&&e.j===k),edges.find(e=>e.i===l&&e.j===k),edges.find(e=>e.i===l&&e.j===j)];
  if(E.every(e=>e.z))paths.push(E);
 }
 let [A,B]=paths.map(hist),N=c.A.reduce((s,x)=>s+(A.get(x)||0)*(B.get(x)||0),0);
 if(N!==expected[t++])throw Error("theta convolution");
}
```

The bridge filter connects the old tensor second-moment saturation test, the Gram-matrix three-point counterexample, and the tournament circuit information-flow principle: attaching tree perspectives contributes no normalized new information, but gluing loops produces an irreducible higher-order term whose sign can alternate. The actual-prime tape calls the distinction forth; the local finite-field probability law still does not prove global simultaneous primality or Gilbreath.
