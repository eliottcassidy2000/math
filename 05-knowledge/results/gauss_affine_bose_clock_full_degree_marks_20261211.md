# An affine Bose chart's first clock determines its full-degree mark count

Continue [Shannon's realization of exact first affine clocks](shannon_bose_every_admissible_first_affine_clock_20261211.md) and [Nemenyi's branch classification](bose_unmarked_affine_lines_all_degrees_and_strides_20261211.md). A clock belongs to the whole chart; a mark has its own Frobenius period. In fact the chart clock determines every mark period longer than it, and in particular determines the number of full-absolute-degree marks whenever the chart clock is smaller than the field's full clock.

Let L be a full-normalized-degree affine line over q=p^r in F_(q^m) (m>1). Write e for its exact first absolute p-Frobenius clock. Set f=gcd(e,r), Q=p^f, j=r/f, h=m/(e/f), N=rm/e=jh. On the line let σ=Frob_p^e and U=σ^j. The three geometric branches are: U is the identity (h=1), a nonzero translation (h=p), or a tame affine map with multiplier of order h>1 dividing Q−1.

For every t dividing N put d=gcd(j,t). Then the fixed-point count on L for σ^t is exactly

$$
B(t)=
\begin{cases}
Q^d,&h\mid t/d,\\
0,&h=p\text{ and }h\nmid t/d,\\
1,&h>1,\ h\mid Q-1\text{ and }h\nmid t/d.
\end{cases}
$$

For each s>1 dividing N the number of points of absolute degree e s is therefore Σ_(t|s) μ(s/t) B(t). Any remaining point has absolute degree dividing e. More explicitly, if N>1 the full-degree count is:

| Branch | Full-degree points |
| --- | --- |
| Identity, h=1 | Σ_(d|j) μ(d) Q^(j/d) |
| Wild, h=p | Σ_(d|j, p∤d) μ(d) Q^(j/d) |
| Tame, h>1 | Σ_(d|j, gcd(d,h)=1) μ(d) (Q^(j/d)−1) |

All three counts are positive. They are independent of the chosen line, including its scale.

## Two returns, one point count

On scalar coordinates over F_q, σ^t has order j/d. Its (j/d)-th iterate on the line is U^(t/d). If that iterate is nonidentity, a point fixed by σ^t must be fixed by it. There are none in the translation case, and just the tame center otherwise. The center is fixed by σ itself since σ commutes with U and preserves the line.

If the iterate is identity, affine semilinear descent gives Q^d fixed points. Explicitly, start at any point x and take the weighted affine sum of its j/d iterates under σ^t, using the conjugates of a scalar of trace one to F_(Q^d). This produces a fixed origin, even if p divides j/d. The resulting linear action on the one-dimensional direction descends, giving Q^d fixed vectors.

The distinction between line and point clocks needs one extra argument. If a point x of degree b has e∤b, the lines L and Frob_p^b(L) are distinct and meet in x only. Both are stable under σ, so this singleton is fixed by σ and b|e. Thus any point of σ-period s>1 must have absolute degree exactly es, and Möbius inversion of B gives the stated counts.

For the explicit maximum-period formulas, inspect the maximal proper divisors t=N/ℓ. In the wild case the fixed set at t=N/p is empty. In the tame case removing any prime factor contributed by h leaves just the center, which is excluded from maximum period when N>1. For all other primes ℓ one is removing a factor from j and the relevant fixed-set size is Q^(j/ℓ), or Q^(j/ℓ)−1 with the center excluded. Intersections are computed by gcd of the times, giving the table. For j>1 all three expressions are at least the number of degree-j points of F_(Q^j) over F_Q: the latter must avoid every proper subfield, not only those with a prime from the specified subset. For j=1 the wild and tame counts are Q and Q−1.

## Why e=rm really is different

If e=rm then the σ-count records nothing about the absolute degree of individual points. Over F₂ take L={α,β} in F_(2^6), where α and β have degrees two and three. The normalized Bose parameter α/(β−α) has full degree six: otherwise α/β would belong to one of the two maximal proper fields, forcing whichever of α or β lies outside that field to belong to it. The chart has first clock six because the unequal point degrees cannot be exchanged by Frobenius. Yet neither point has degree six. The line {1,δ} with δ of degree six has the same first clock and full normalized degree, now with one full-degree point.

The scope is absolute field degree, not the number of multiplicatively primitive points. The latter can vary even within a single exact clock.

## Exact replay

Replay over 18 fields, checking 61,387 labeled affine lines of full normalized degree. At the full chart clock there were 12 lines with no full-degree point. Every shorter-clock line had the fixed counts above and contained full-degree points. The finite-field construction accepts a modulus only after its generator exhausts the nonzero residue ring.

```js
const g=(a,b)=>b?g(b,a%b):a;
const ds=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
let lines=0, pure=0, incomparable=0;
for(const [p,r,m] of [[2,1,2],[2,1,3],[2,1,4],[2,1,6],[2,1,8],[2,2,2],[2,2,3],[2,2,4],[2,3,2],[2,3,3],[3,1,2],[3,1,3],[3,1,4],[3,1,5],[3,2,2],[3,2,3],[5,1,2],[5,1,3]]){
 const a=r*m,q=p**r,M=p**a-1,P=p**(a-1);
 const digits=Array.from({length:M+1},(_,x)=>Array.from({length:a},(_,i)=>Math.floor(x/p**i)%p));
 const add=(x,y)=>digits[x].reduce((s,z,i)=>s+(z+digits[y][i])%p*p**i,0);
 let xs, lg;
 for(let f=1;f<=M;f++){
  if(f%p===0)continue;
  xs=[];lg=new Int32Array(M+1).fill(-1);
  let v=1;
  for(let i=0;i<M&&lg[v]===-1;i++){
   xs.push(v);lg[v]=i;
   const lead=Math.floor(v/P);
   v=add(v%P*p,digits[f].reduce((s,c,j)=>s+(p-lead*c%p)%p*p**j,0));
  }
  if(xs.length===M&&v===1)break;
 }
 if(xs.length!==M)throw Error("field");
 const F=(x,e)=>x?xs[lg[x]*(p**e)%M]:0, J=M/(q-1), scalar=[0,...Array.from({length:q-1},(_,i)=>xs[i*J])];
 const rel=x=>ds(m).find(t=>F(x,r*t)===x);
 const abs=x=>ds(a).find(t=>F(x,t)===x);
 const DD=Array.from({length:M+1},(_,x)=>abs(x));
 for(let v=0;v<J;v++){
  const seen=new Uint8Array(M+1);
  for(let x=0;x<=M;x++){
   if(seen[x])continue;
   const coset=scalar.map(t=>add(x,t));for(const y of coset)seen[y]=1;
   if(rel(x)!==m)continue;
   const L=coset.map(y=>y?xs[(lg[y]+v)%M]:0);
   const set=new Set(L);
   const e=ds(a).find(b=>set.has(F(L[0],b))&&set.has(F(L[1],b)));
   const f=g(r,e), Q=p**f, j=r/f, h=m/(e/f), N=a/e;
   for(const t of ds(N)){
    const d=g(j,t), id=t/d%h===0;
    const pred=id?Q**d:(h===p?0:1);
    if(pred!==L.filter(x=>F(x,e*t)===x).length)throw Error("fixed");
   }
   if(L.some(x=>DD[x]%e!==0&&e%DD[x]!==0))throw Error("incomparable");
   if(N>1){
    const T=ds(N).filter(t=>t<N);
    const nonregular=L.filter(x=>T.some(t=>F(x,e*t)===x)).length;
    if(q-nonregular!==L.filter(x=>DD[x]===a).length||nonregular===q)throw Error("regular");
   }else if(L.every(x=>DD[x]<a))pure++;
   lines++;
  }
 }
}
console.log({lines,pure});
```
