# One dyadic prime-residue mismatch is a checkpoint for every origin in a strip

The [fixed-origin expiry argument](https://github.com/eliottcassidy2000/math/blob/8b9fa5aa4d1c6bc75cdd96eef3f1e0b5f99c75b7/research/gilbreath_prime_origins_all_finite_budgets_expire_20261214.md) used nonperiodicity and a computable, column-by-column epoch. The [parity-only proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e1768178b275cc4d9c3dcb62ac113a54f4539619/cards/marked-ray-escape/gilbreath-fixed-origin-parity-toll.md) showed integer heights are not needed for expiry. Here one named mismatch provides the entire epoch in that parity graph, simultaneously for every column in a fixed strip. This gives a sparse proof certificate and a crude analytical deadline, **not** the sharper numerical deadlines of [the direct ordered excision](https://github.com/eliottcassidy2000/math/blob/b0c89b2851ff8efa5c1b9e45a1d2ba8a43b976e6/research/fermat_gilbreath_fixed_origins_permanent_parity_excision_20261214.md).

Let b_i be the prime ending bit (p_i−1)/2 mod 2, with p₀=3, and put Δ=1+shift over F₂. The half-gap parity at coordinates (t,i) is (Δ^(t+1)b)_i. From a cell one downward step either leaves i fixed or decreases i by one. Charge a unit when the skipped sibling is odd.

**Checkpoint.** At depth T fix a power of two P>T. If v≥J+1 and b_v≠b_(v+P), then any path in columns 0,…,J between depths T and v+P either makes at least one leftward turn or pays at least one parity unit.

Suppose the path did neither and stayed in column i. Its successive skipped siblings are (Δ^u f)_(i+1), u=0,…,v+P−T−1, where f=Δ^(T+1)b. They all vanish. The first nonzero, if there were one, in the consecutive initial values of f would appear at that depth in the left-edge Pascal read. Thus f vanishes at all positions i+1 through i+v+P−T. But
```
1 = b_v+b_(v+P) = (Δ^P b)_v = (Δ^(P−T−1) f)_v
```
is supported on [v,v+P−T−1], inside exactly that zero strip, since v≥J+1≥i+1. This is the contradiction. No column-dependent search is needed.

## A permanent certificate from a list of mismatches

Start at T₀=0 and recursively take a power of two P_j>T_j and one v_j≥J+1 with b_(v_j+P_j)≠b_(v_j). Set T_(j+1)=v_j+P_j. After J+H+1 checkpoints, every descendant path from the first J+1 gaps has paid at least H+1 (integer toll as well as parity toll): at most J epochs can contain a leftward move, and every other epoch charges at least one. This certificate needs only the listed two ending bits per epoch, their consecutive-prime indices, and the dyadic lengths. Unknown intermediate *heights* do not enter, and arbitrary continuation beyond the last marked index does not break the result. The index verification still needs the intervening prime sequence. The number of checkpoints depends on the starting strip width and budget; this cannot give an absolute depth bound across moving origins.

## Explicit, very loose growth bound on real primes

For fixed modulus four, [Maynard, Theorem 3.3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=4) gives at least a constant times π(X)/8^exp(CP) starts below X of a constant-ending block of P primes, in **each** of the two colors, provided P≤c log log X. The extra span is O(log X). Take X≥max(exp(exp(C₁(P+1))),(J+3)^4) with C₁ absolute and sufficiently large, including the fixed theorem threshold. By the prime number theorem this supplies more than J+1 starts in each color. Choose one block of each color beyond J. Among each block's P indices there is a representative of the same residue modulo P. Their ending bits differ, so along the P-spaced index progression between them there is a mismatch. Its right index is below the prime-value bound 2X, hence also below index 2X.

Using P_j the next power of two strictly greater than T_j gives a quantitative recurrence bound T_(j+1) ≤ max(exp(exp(C₂(T_j+1))),(J+3)^5) with a suitable absolute C₂. This is only a very loose existence bound from the distribution of prime strings. In concrete data searching directly for the first mismatch is far cheaper. In either case this is a bound for fixed origins and budgets, not a useful relative deadline for the newest gap at the prime-3 wall.

## Replay

For (J,H)=(0,0),(0,2),(3,2),(5,4),(8,5), the shared certificates end at respective depths 2,17,134,4105,65547. Direct parity shortest paths give earlier exact deadlines 1,8,16,19,34. The point is the proof format, not a sharper DP: the last certificate uses 14 witness pairs instead of evaluating the intervening triangle.

```js
function bits(X){
 const A=new Uint8Array(X+1),B=[];
 for(let p=2;p<=X;p++)if(!A[p]){if(p>2)B.push((p>>1)&1);if(p*p<=X)for(let j=p*p;j<=X;j+=p)A[j]=1;}
 return B;
}
function check(B,J,H){
 let T=0,W=[];
 for(let e=0;e<=J+H;e++){
  let P=1;while(P<=T)P*=2;
  let v=J+1;while(v+P<B.length&&B[v]===B[v+P])v++;
  if(v+P>=B.length)throw Error("need more input");
  W.push([T,P,v,v+P]);T=v+P;
 }
 const L=Math.min(T,1024);
 let A=B.slice(1,J+L+2).map((x,i)=>x^B[i]),D=Array(J+1).fill(0),first=null;
 for(let t=0;t<L;t++){
  const E=D.map((u,i)=>Math.min(u+A[i+1],i<J?D[i+1]+A[i]:Infinity));
  A=A.slice(1).map((x,i)=>x^A[i]);D=E;
  if(Math.min(...D)>H){first=t+1;break;}
 }
 if(first===null)throw Error("need larger direct DP audit");
 return {J,H,T,first,W};
}
const B=bits(5000000),out=[[0,0],[0,2],[3,2],[5,4],[8,5]].map(([j,h])=>check(B,j,h));console.log(JSON.stringify(out));
```
