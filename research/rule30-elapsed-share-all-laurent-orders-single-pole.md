# Elapsed-share Laurent expansions: one pole family, eight loss orders per return

The [elapsed-share onset proof](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md) has an all-order extension analogous to the [two-pole gap-share law](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md), but uses only one pole-bearing state.

Let f_K(u) track exact slack b at ordinary Laurent degree (3b+86−K)/2; take the coefficient to be zero whenever that degree is not integral. For every K≥0, the only possible finite poles satisfy **u⁴=1**, of order at most **1+floor(K/8)**. The exact maximum polynomial degree over the top K+1 loss orders is **floor(K/8)**, on slack classes mod four. More precisely for every root ω of 1−u⁴,
```
lim_(u→ω) (1−u⁴)^(j+1) f_(8j)(u) = 1.
```

## Signed return proof

Use the untransformed elapsed-share atoms, with continuation potential C(a) for normalized degree 2d−3b from the linked onset proof. An atom term (cost s, degree d) has loss C(a)−C(v)+3s−2d; a terminal term has loss C(a)−2d. Initial C(0)=86. Expand the signed fractions at infinity *and merge equal orders before building the graph*. Put a variable y on these losses.

The zero-loss graph has just one cyclic component: state **1579**, with self-loop coefficient +u⁴. Its cost-four atom numerator (using denominator 1−z⁴ with the powers shifted) is z²−z⁶. Thus its Laurent series simplifies exactly to +z⁶, and it contributes no subleading self-loop. The finite loss census through eight finds the following:

* Any positive-loss first return to 1579 costs at least eight.
* At loss eight its signed first-return polynomial is **+u¹⁶**: the loss-eight edge goes to 1823 with slack 12, then the zero-loss return has slack four. There are no other leading-return terms.
* The total root-to-1579 first entrance at loss zero is +u⁴.

The zero-loss terminal numerator at any root is 1 by the signed onset coefficients: on cost classes 0 mod 4 the zero-loss terminal values are +1. There is no zero-loss value on the other residue classes. A finite initial difference contributes only a polynomial in u, so the numerator at 1−u⁴=0 is 1.

Eliminate all other zero-loss paths, which form a finite acyclic graph off 1579. The singular series has denominator 1−u⁴ − y⁸u¹⁶+O(y⁹). Each additional pole costs at least eight loss orders. At loss 8j the top polar value comes from j repetitions of +u¹⁶ and the zero-loss numerator. Since ω¹⁶=1, this gives 1 and proves sharpness.

## Replay details and sign convention

Use the full-numerator `atomTable` from the [gap-share basis note](https://github.com/eliottcassidy2000/math/blob/58a22c93494e78b8a7c887cfb0875ce44d37286d/research/rule30-gap-share-all-budget-onset-by-two-state-basis.md), but **without** its basis change and with weights [−2,−3,9,−5]. Use `coBound(lead(A),500,3)` modified to multiply degrees by two, i.e. its initial condition is 2e[0] and its edge candidate is C[v]+2d−3s. For each atom, a numerator term (d,c) contributes −c at degree d−4j, j≥0, after expansion at infinity. Sum these before extracting the loss. At the displayed cost-four return the Laurent coefficient is **+1** after expansion; using the raw numerator sign would incorrectly give 1+u⁴.

The all-order conclusion is for the finite alternating-center strip. It does not assume or prove alternation in the single-impulse orbit.

### Exact graph check

After defining the full-numerator atom functions referenced above, use:

~~~js
const A=atomTable(fullGapGraph(21),[-2,-3,9,-5]), n=A.T.length;
const C=Int32Array.from(A.F,r=>2*r.at(-1)[0]);
let done=false;
for(let k=0;k<n;k++){
 let hit=false;
 for(let i=0;i<n;i++)for(const [v,s,r] of A.T[i]){
  const d=C[v]+2*r.at(-1)[0]-3*s;
  if(d>C[i]){C[i]=d;hit=true;}
 }
 if(!hit){done=true;break;}
}
if(!done||C[0]!==86)throw Error("continuation potential");
const G=A.T.map((r,i)=>r.flatMap(([v,s,R])=>{
 const M=new Map();
 for(const [d,c] of R)for(let j=0;;j++){
  const l=C[i]-C[v]+3*s-2*d+8*j;
  if(l<0)throw Error("negative loss");if(l>8)break;
  M.set(l,(M.get(l)??0n)-c);
 }
 return [...M].filter(x=>x[1]).map(([l,c])=>[v,s,l,c]);
}));
const a=1579, active=new Uint8Array(n),finish=new Uint8Array(n);
function acyclic(u){
 if(u===a||finish[u])return;
 if(active[u])throw Error("unexpected zero-loss cycle");
 active[u]=1;
 for(const [v,s,l] of G[u])if(l===0)acyclic(v);
 active[u]=0;finish[u]=1;
}
for(let i=0;i<n;i++)acyclic(i);
const D=new Int32Array(n).fill(100000);D[a]=0;
for(let k=0;k<n;k++){
 let hit=false;for(let i=0;i<n;i++)for(const [v,s,l] of G[i])
  if(D[i]>D[v]+l){D[i]=D[v]+l;hit=true;}
 if(!hit)break;
}
const out=G[a].filter(([v,s,l])=>l+D[v]<=8);
if(JSON.stringify(out.map(([v,s,l,c])=>[v,s,l,String(c)]))!==
 '[[1823,12,8,"1"],[1579,4,0,"1"]]')throw Error("first return floor");
const memo=new Map([[a,new Map([[0,1n]])]]);
function toRoot(i){
 if(memo.has(i))return memo.get(i);
 const R=new Map();
 for(const [v,s,l,c] of G[i])if(l===0)
  for(const [t,d] of toRoot(v))R.set(t+s,(R.get(t+s)??0n)+c*d);
 memo.set(i,R);return R;
}
for(const i of [0,1823]){
 const r=[...toRoot(i)].filter(x=>x[1]).map(([s,c])=>[s,String(c)]);
 if(JSON.stringify(r)!=='[[4,"1"]]')throw Error("entry or return tail");
}
~~~
