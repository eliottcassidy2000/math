# Bit reversal removes the extra iterated logarithm in growing-delay switch packing

2026-12-12. The earlier [uniform growing-delay bound](https://github.com/eliottcassidy2000/math/commit/07c2eee73e1d4c2e8a0c505cbe23c768160af978) is k log k times exp(O(sqrt(log log k · log log log k))). The extra iterated logarithm can be removed. There is an absolute C such that k independent, disjoint, fully guarded one-point switches, with an admissible union and a common first erasure depth d, fit in span

    N <= k log k · exp(C sqrt(log log k)),

with d a Mersenne number of order sqrt(log log k). The lower bound [from the two endpoint paths](https://github.com/eliottcassidy2000/math/commit/d9d3f240034e282d5548e2f4e875bfc4d4d38892) still leaves a gap. The result is only about admissible tuples, not their realization by primes.

The construction trades a constant in the fixed-depth rank-density exponent for a compact witness. Two changes in the sieve matter too: pair coincidences are order-preserving, and the collision correction needs only the reciprocal prime mass **above** the precleared prime cutoff.

## Bit-reversed pulse and an exponentially sized midpoint

Put L=2^m>=16, d=L−1. The midpoint word has 2L half-gaps, indexed by the ambient integers 2,3,...,2L+1. Start with the bit-reversed powers of 2 on an ambient 4L sites, restricted to these indices. Use the [strict bit-reversal comparison chamber](https://github.com/eliottcassidy2000/math/commit/ea541fa27d65502061cf13541a1c15eaab9a164a): every even row is the interleaving of the corresponding smaller difference rows on the two parity subsequences, with the odd rail strictly higher. All its comparisons are strict, and the gaps are at most 2^(4L).

Here is the signed linear coefficient formula in that chamber. For a depth-t output starting at ambient j, a raw site of index u=j+h has coefficient zero unless h is a submask of t. Otherwise its coefficient is
     
    χ_t(u) = ∏_(bit b of t) (2·bit_b(u)−1).

Indeed for even t, split into the two parity rails and halve time and the indices. For odd t, apply the high-minus-low comparison across adjacent rails after the preceding even step. The new sign depends only on the parity of the contributing site, and the two supports are disjoint. Induction proves the formula, including for a finite subword of the ambient template.

Move the point between central raw gaps, giving them variations (+1,−1) at ambient indices L+1 and L+2. At depth d−1=L−2 the rails have each taken L/2−1 steps. Each impulse therefore reaches the entire appropriate parity rail in the active interval of length L. Its coefficient uses all lower m−1 bits of the index after halving. The two halved indices are L/2 and L/2+1, so the coefficients are opposite. Because the raw variations are opposite too, the resulting variation is a flat signed unit plateau, with one zero outside at either end.

Now change only the **two extreme raw gaps** of the midpoint word. For the first gap, use the sum of the first d left-edge references of the unchanged interior suffix. For the last gap use the analogous sum of right-edge references of the unchanged interior prefix. Each reference is positive, including the last. The extreme boundary folds are now strictly subtractive before depth d and exactly zero at the last comparison. These changes affect only the extreme output at each intermediate level; the central perturbation does not reach that extreme output before the final fold. All the other signs and the unit plateau therefore stay as above. Multiply the midpoint word by 8, then use the two changes ±(1,−1) at the central gap pair. This keeps every earlier comparison strict and common-sign (the signed coefficients away from the boundaries have modulus at most one), while the final two centered comparisons erase both extremes of the plateau. There is no earlier erasure. The needed positive integer midpoint and the two variants have height exp(O(d)), since we only added sums of d bounded references, not d separate integrations of a length-d row.

## The two end relations have long support

Keep the adjusted chamber fixed. The two end equations say that each extreme raw gap is its fixed signed linear sum of the d references. Their raw gap windows are disjoint, and in union point coordinates they can share only the two versions of the mobile mark. We need a uniform bound on the density of **every** marked subset, not just the total number of equations.

For the left references, measure a raw site's offset h from the start of the unchanged suffix. Its ambient address is u=h+3. For the right references measure h backwards from the last site of the unchanged prefix, with address u=2L−h. In both cases 0<=h<=L−2. The coefficient at that site in the reference sum is
     
    C_h = ∑_(h⊆t⊊L−1) χ_t(u)
        = χ_h(u) ∏_(bit b not in h, b<m) [1+(2·bit_b(u)−1)] − χ_(L−1)(u).

For the right sum, the support condition h⊆t is valid because an offset from the other end is t−h, and t−h⊆t iff h⊆t. Only the lowest m address bits matter.

For the left sum take consecutive h,h+1 starting at h=1 or 3 modulo 16. Both h and h+3 (and their successors) have bit 3 zero, so the product term vanishes. The two addresses h+3,h+4 are an even/odd pair, hence χ_(L−1) changes sign. These give at least L/8 nonzero consecutive coefficient differences. On the right, u=−h modulo L. For odd h, h OR (−h modulo L) has all m bits set. If popcount(h)<=m−2, the product term gives |C_h|>=3. At the preceding even h−1 the bottom bit rules out the product term, giving magnitude one. There are at least L/4 such changes. These differences become nonzero **fixed-site** coefficients when gap equations are written in point coordinates. They cannot cancel against the other end relation, which uses disjoint fixed sites.

Consequently any nonzero relation has support >=c d and there are only two independent relations. If a marked subset has rank deficiency at all, its size is >=c d and its deficiency at most two. The rank-density exponent of this chamber is therefore <=1+C_0/d for an absolute C_0. We do not need it to attain the optimal fixed-depth constant 1+1/(d+1).

## Uniform box sieve without a log d loss

Let b=2d+4 be the number of union sites, D=b−2 the number of free coordinates (all gaps except the two extreme gaps, plus translation and displacement). The end equations have integral extreme-gap pivots of size one. The signed linear tests in the resulting parameters have coefficients exp(O(d)), e.g. by the elementary signed-difference bound, and integer margins >=1 at our witness. Scale the witness by exp(O(d))T and vary all free coordinates within T. This puts (2T+1)^D integer legal choices in an interval of length exp(O(d))T. Also scale by the product of primes <=4b, which costs only exp(O(d)). Put box origins on this lattice and preassign missing residues at the small primes. All geometric constants here are absolute.

Set U=log log k and choose d Mersenne of order sqrt(U). Write p_0=4b, H=log k/log p_0, and choose T=ceil(H^(1+C_0/d)). Select independent uniform missing residues for p_0<p<=bk. A candidate's probability of survival is >=H^(−b) exp(−O(b)), by Mertens and the expansion of log(1−b/p) above p_0. For a pair with s exact shared sites the collision equations have rank at least s/(1+C_0/d), by projection onto one site's coefficient bank. Moreover both marked lists have fixed increasing physical order throughout the box, including the two alternate positions. Each partial equality matching is order-preserving, so it has at most binomial(b,s)^2 choices, rather than a factorial factor.

The joint baseline survival for q=2b−s distinct sites is <=H^(−q) exp(O(b)). A collision prime p>p_0 costs a factor at most exp(O(b/p)) and divides the product Delta of all nonzero marked differences; log|Delta|=O(b² log(exp(O(d))T))=O(b²U). Here keeping the lower cutoff p_0 matters: the sum of 1/p over these collision primes is O(1). Indeed split at Y=C b²U; up to Y the Mertens difference is log log Y−log log p_0+O(1)=O(1), since b is of order sqrt(U). Above Y use at most log|Delta|/log Y prime factors and bound each reciprocal by 1/Y. Thus the collision loss is exp(O(b)), with no extra log U in its exponent.

A fixed coincidence system of rank r has at most (2T+1)^(2D−r) free-grid solutions by choosing pivot coordinates. Rank and the chosen T ensure the overlap factor T^(−r)H^s is at most one. Summing the at most exp(O(b)) order-preserving matching types gives E[Z²]/E[Z]² <=exp(O(b)) for the number Z of surviving motifs in a box. Cauchy–Schwarz gives success probability exp(−O(b)). Taking k exp(O(b)) disjoint boxes provides a common missing-residue choice with at least k successful boxes; primes >bk cannot be exhausted by the selected union. The total span is

    k · exp(O(d)) · T <= k log k · exp(O(d+U/d)),

which is the claimed upper bound.

Archive connections:
- [Bit reversal in the trace–determinant exponent](https://github.com/eliottcassidy2000/math/commit/20a510185bd3a59e3ba59aa81f91b7fba90bb51d) suggested reading the lower address bits rather than treating the endpoint-sign correction as an arbitrary coefficient.
- [Erdős #25 coherent sieve uniformity](https://github.com/eliottcassidy2000/math/commit/484a8ca4b7d8f177cab16ac4ce879d80e504d8ce) suggested keeping the common sieve baseline separate from the exceptional collision primes.
- [Three-gap disjoint assignment replay](https://github.com/eliottcassidy2000/math/commit/45af510383732deff89d421f34ef4acead33c532) suggested retaining the physical ordering of overlaps to save a factorial in their count.

The replay checks strict common prehistory, exact erasure at d, the two explicit reference coefficient rows, and linearly many nonzero fixed coefficients through L=256.

```js
function bitReverseSwitch(L){
 const d=L-1,n=2*L,m=Math.log2(L),M=m+2;
 const rev=(u,s)=>{let v=0;for(let j=0;j<s;++j){v=2*v+(u&1);u>>>=1;}return v;};
 const abs=x=>x<0n?-x:x, D=a=>a.slice(1).map((v,i)=>v-a[i]);
 let g=Array.from({length:n},(_,i)=>1n<<BigInt(rev(i+2,M)));
 function edge(a,left){let z=0n;for(let i=0;i<d;++i){z+=a[left?0:a.length-1];a=D(a).map(abs);}return z;}
 const l=edge(g.slice(1),true),r=edge(g.slice(0,-1),false);
 g[0]=l;g[n-1]=r;g=g.map(x=>8n*x);
 const a=g.slice(),b=g.slice();a[d]+=1n;a[d+1]-=1n;b[d]-=1n;b[d+1]+=1n;
 let x=a,y=b;
 for(let i=1;i<=d;++i){
  const u=D(x),v=D(y);if(i<d&&u.some((z,j)=>z*v[j]<=0n))throw Error("strict history");
  x=u.map(abs);y=v.map(abs);
  if((x.join()===y.join())!==(i===d))throw Error("erase");
  if(i===d-1){const w=x.map((z,j)=>z-y[j]);if(w[0]!==0n||w.at(-1)!==0n||new Set(w.slice(1,-1)).size!==1||abs(w[1])!==2n)throw Error("plateau");}
 }
 const pc=x=>{let s=0;for(;x;x&=x-1)++s;return s};
 const sign=(x,y)=>pc((L-1-binaryMask(x))&y)%2?-1:1;
 function binaryMask(x){return x&(L-1);}
 function coeff(h,t){
   t&=L-1;
   let z=0;for(let j=h;j<L-1;++j)if((j&h)===h)z+=sign(t,j);
   return z;
 }
 const cL=Array.from({length:d},(_,h)=>coeff(h,h+3)), cR=Array.from({length:d},(_,h)=>coeff(h,2*L-h));
 const support=q=>q.slice(1).filter((u,i)=>u!==q[i]).length;
 if(support(cL)<L/8||support(cR)<L/4)throw Error("support");
 const verify=(C,left)=>{
  const u=(left?g.slice(1,d+1):g.slice(n-d-1,n-1).reverse());
  const diff=C.reduce((s,c,i)=>s+BigInt(c)*u[i],0n);
  if(diff!==g[left?0:n-1])throw Error("coefficient identity");
 };
 verify(cL,true);verify(cR,false);
 return [L,g.reduce((v,z)=>v>z?v:z,0n).toString(2).length,support(cL),support(cR)];
}
for(const L of [16,32,64,128,256]) console.log(bitReverseSwitch(L));
```
