# The dimension of a prime clock, and a 175-vertex one-arc switch

This is a continuation of the [ordinary one-arc encoding](README.md) and [the mod-19 seam census](../hadwiger_nelson_mod19_tournament_20261208.md). It separates the dimension required to preserve a cyclic symmetry from the dimension in which individual contacts can be switched.

## 1. A sharp dimension theorem

Let p be an odd prime and S a nonempty symmetric subset of the nonzero residues, with |S|=2r. The least dimension of an injective, translation-equivariant unit-distance realization of Cay(Z/p,S) is **2r**. Translation-equivariant means that one Euclidean isometry induces the shift of the labels by one. At the minimum the realization is faithful: nonedges have nonunit distance.

Move the origin to the barycenter and restrict to the affine span of the points. The shift is now orthogonal of order p. Its orbit uses some k distinct nonzero conjugate Fourier pairs; a given frequency pair needs only one real plane, since the cyclic orbit of the projection of the base point onto its whole isotypic space spans at most two dimensions. Thus the squared length at displacement s is

    L(s) = sum_a 2 w_a(1 - cos(2 pi a s/p)),     w_a > 0.

The Fourier support of L−1 has size at most 2k+1, including frequency zero, and L(0)−1=−1. [Tao's sharp prime-order uncertainty inequality](https://arxiv.org/abs/math/0308286) gives at most 2k zeros, hence k≥r. Conversely the regular simplex gives a positive solution to the r distinct equations L(s)=1. Conic Carathéodory reduces the nonnegative combination to at most r generators, hence exactly r by the lower bound. One nonzero frequency already separates all labels because p is prime. Any additional unit displacement would add a pair of zeros and violate the same bound.

## 2. The same Fourier support rules out every equilibrium stress

In a sharp realization, consider the map from all vertex positions to the vector of squared lengths on S-edges. A dependence among the gradients would give a symmetric stress matrix M whose rows annihilate the all-ones vector and the coordinate columns. Each row is supported only at its vertex and its 2r neighbors. The coordinate columns span the active sine and cosine functions, so its Fourier transform has zeros at those 2r frequencies and at frequency zero. A nonzero row supported on at most 2r+1 addresses cannot have 2r+1 Fourier zeros, again by prime uncertainty. Thus M=0 and the squared edge-length map is a submersion. Arbitrary sufficiently small perturbations of the squared edge lengths are independently possible without creating nonedges or coincident sites.

Consequently **every spanning subgraph of the sharp cyclic model has a faithful realization in the same dimension**, with no requirement to keep cyclic symmetry. Simultaneously set the removed edges to squared length 1+epsilon, keep the others fixed, and choose a sufficiently small positive rational epsilon. The system is semialgebraic over Q, so its real solution implies a solution in the real algebraic numbers by real-closed-field transfer. This certifies existence of algebraic realizations, not an explicit coordinate list.

At p=19, U=<8> gives the six-dimensional sharp translation-equivariant model; U∪2U gives the twelve-dimensional one. The latter has 114 edges and thus realizes all 2^114 labeled contact-deletion patterns in R^12. In particular deleting {0,1} in both and toggling {0,14} gives the exact 6/7 contact switch in R^12. A single-edge change necessarily breaks the full cyclic action. Neither the nonsymmetric minimum dimension nor the plane problem follows.

The minimum models can also keep rotation by 8 before any contact edit. Partition the 18 frequencies into K_i=2^i U, i=0,1,2. Let c_i be the sum of cos(2 pi a/19) over a in K_i. One equally weighted orbit gives a constant distance on U. For U∪2U use two equally weighted-within-orbit groups whose differences c_i−c_(i+1) have opposite signs, and tune their two positive weights to cancel the difference. The c_i are distinct: equality would give a nonzero rational polynomial relation at the primitive 19th root with zero constant coefficient and degree at most 18, whereas its minimal polynomial is 1+X+...+X^18. The three differences sum to zero, so two opposite signs exist. This preserves the arithmetic order-three rotation and inversion at the exact translation-equivariant minima.

## 3. An ordinary tournament bit on 175 vertices

The ordered guard reduction only needs guards at boundaries between independent blocks. Given an upper-bound seven-coloring of the input graph, put its color classes in order and put a guard at each nonempty class boundary. Each actual edge then straddles at least one guard. A reversed site arc in a six-dicoloring forces its endpoints to have different colors, because an intervening guard uses all six colors and a same-color guard vertex would close a directed triangle. Conversely a proper six-coloring of the input extends independently over every guard. A proper seven-coloring likewise extends. Optimizing the order for this scheme requires exactly chi(F)−1 guard positions: every legal segment is independent. For plane input a fixed standard seven-color tiling supplies the upper-bound grouping without knowing the answer.

**A smaller guard:** use the 27-vertex Paley tournament over F_3[t]/(t^3−t+1), and delete zero. The full board has no transitive 6-set (all transitive subset counts by size are 27, 351, 2106, 5265, 4212, then zero). Every color class of the 26-vertex guard therefore holds at most five sites, so five colors cannot suffice. Six color classes of the full board, given as vertex bit masks, are:
    101711872, 13111296, 17088544, 67096, 2230532, 8387.
Restriction gives a six-coloring of the guard. This is best among induced subboards of that particular Paley board: deleting zero and one gives a five-coloring, certified below, and field translations and square multipliers act transitively on unordered pairs.

Use the known seven-coloring of the 7-side of the [19-site gate](README.md) to set the common order for both sides. Six 26-vertex guards give **19+6·26=175 vertices**. Exactly one arc differs; one ordinary tournament needs six transitive color classes and the other needs seven. Any finite plane input needs at most n+156 vertices in this reduction. This is the unmarked tournament readout; it does not assert a planar realization of the switch.

## Exact guard replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
const mod=x=>(x%3+3)%3;
const coeff=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const enc=x=>x.reduce((a,b,i)=>a+mod(b)*3**i,0);
const add=(x,y)=>enc(coeff(x).map((a,i)=>a+coeff(y)[i]));
function mul(x,y){
  const a=coeff(x),b=coeff(y),c=Array(5).fill(0);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
  for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]-=c[i];}
  return enc(c.slice(0,3));
}
const U=[...new Set(Array.from({length:26},(_,i)=>mul(i+1,i+1)))];
const F=(1<<27)-1;
const A=Array.from({length:27},(_,i)=>U.reduce((m,x)=>m|(1<<add(i,x)),0));
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)check(((A[i]>>j)&1)!==((A[j]>>i)&1));
const transitive=new Set(),counts=Array(28).fill(0);
function enumerate(rest,used,k){
  check(!transitive.has(used));transitive.add(used);counts[k]++;
  for(let q=rest;q;){let b=q&-q;q^=b;enumerate(rest&A[31-Math.clz32(b)],used|b,k+1);}
}
enumerate(F,0,0);
check(counts.slice(0,7).join()==="1,27,351,2106,5265,4212,0");
check(counts.slice(6).every(x=>x===0));
function partition(masks,target){
  let seen=0;for(let m of masks){check(!(seen&m)&&transitive.has(m));seen|=m;}
  check(seen===target);
}
partition([101711872,13111296,17088544,67096,2230532,8387],F);
partition([7389184,593992,17041924,8520834,8497].map(m=>m<<2),F^3);
```
