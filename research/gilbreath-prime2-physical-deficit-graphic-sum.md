# The physically ordered ordinary high register is graphic at every deficit spread

The [abstract three-band Fano obstruction](https://github.com/eliottcassidy2000/math/blob/e2fb9fb3eb0810da715cd677c682559b5f189f1b/research/gilbreath-prime2-three-band-fano-minor-and-bounded-width-rank.md) is real when each high mark can be specified independently. But in the **ordinary unmerged physical corner representation**, with 0≤Δc≤ΔE and only live low coefficients used, the entire uncropped high-generator matroid is graphic, separately in each view, for arbitrarily many raw deficit shells. It is a chain of graph pieces glued along pairs of vertices. This is an exact high-space oracle; a cropped tensor still needs the low factors and the boundary test, and no prime-route exclusion is claimed.

## Per-shell edges

Use [Kaczynski's raw deficit](https://github.com/eliottcassidy2000/math/blob/5db185b5475acf303e13d673e0d98ad94822db51/research/gilbreath-prime2-deficit-shells-no-wrap-borrow-six-rank.md): W=floor((E−c)/Q), s=floor(c/Q), d=floor(E/Q), and β=d−s−W. These are the ordinary labels; do not substitute rational packet endpoints. Both W and s are nondecreasing along the route. Before cropping write a high vector as x^(j−s)(1+x)^s and set y=1+x. Within shell w divide by the common factor x^w. Without a live borrow, the row is y^s. If β=1, the possible factors are X=y^s x, Y=y^s, X+Y=y^(s+1); the last arises when the corresponding ordinary atom is combined across the paired physical views. A dead low coefficient creates no edge. These are all graph columns: monomials connect the named degree to a local ground vertex, and y^s x connects s and s+1.

## Why an arbitrary number of shells can be glued exactly

Use common shifts so the first deficit w₀ and origin s₀ become zero; this is a single injective rational rescaling. Consider the next nonempty shell w, with smallest origin s*. Its ambient vectors are divisible by x^(w−w₀) y^(s*−s₀). Let w' and s' be the last older shell and largest older origin. Old vectors have degrees at most (w'−w₀)+(s'−s₀)+1, because after dividing by their shell factor their local degree is at most their origin plus one. Since w'≤w−1 and s'≤s*, an old vector lying in the new ambient space is zero unless both inequalities are equalities, and even then it lies on the single common line
```
x^(w−w₀) y^(s*−s₀).
```
Relative to the older shell that line is the edge joining s* to s*+1; relative to the newer shell it is the edge joining its ground vertex to s*. This is a statement about the common ambient intersection, not an assertion that every selected edge set spans that line.

Thus if consecutive raw shells differ by exactly one and the older last origin equals the newer first origin, identify those two pairs of graph vertices. Otherwise use disjoint graphs. The seam edge itself is not inserted. For any chosen subset of actual columns, dependence across a seam exists exactly when each side spans its boundary line. In the glued graph this means each side connects the two shared vertices, producing exactly one extra cycle across the seam. Formally the graph rank of the union is the sum of ranks minus one iff both sides connect the shared terminals; the subspace dimension has the same formula by the one-line intersection. Induct in shell order to get equality of **all subset ranks**. The vertex identifications are made once using the full marked register; the subset-rank assertion is unchanged if some chosen subset leaves all its seam edges absent (the boundary is then disconnected as appropriate).

This explains why ordinary monotone physical shells have a sharper answer than the relaxed three-band Fano fixtures, which allow marks that do not obey the live-low-coefficient restriction. It also explains why merely adding the per-shell graph ranks can overcharge: in a small exact-mask fixture the split bound is 4 but the glued rank is 3.

Use union-find for the resulting uncropped high dictionary. For full tensor rank, retain the actual low vectors and use the [exact shared boundary-jet correction](https://github.com/eliottcassidy2000/math/blob/7a45640774689749b894a44b1e3086e41035354f/research/gilbreath-prime2-exact-cropped-tensor-by-boundary-jet.md); a general projection or a subsequent summation of tensors need not preserve this graphic matroid. Other archive connections: [rooted tournament incidence cuts](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md); [the common phase of a six-frame pair](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md); [the dyadic finite rank seam](https://github.com/eliottcassidy2000/math/blob/1f3add8784d3200ce3e383911a06a805aa92b03a/research/heraclitus-gilbreath-paley-lucas-lane-projection-dichotomy.md).

## Exact replay

The replay uses live low scalars, all three views and interpolable raw addresses, including negative origins. The lemma proves equality for arbitrary subsets with the fixed graph; the randomized test compares full dictionaries on 60,000 view instances.

```javascript

const bit=(a,b)=>b>=0&&((a&b)===b)?1:0;
function poly(h){let v=0n;for(let k=h;;k=(k-1)&h){v^=1n<<BigInt(k);if(!k)break}return v}
function rows(A,Q,view){
 const P=Q/2, w0=Math.min(...A.map(([e,c])=>Math.floor((e-c)/Q))),s0=Math.min(...A.map(([,c])=>Math.floor(c/Q))), R=[];
 for(const [e,c] of A){
  const d=Math.floor(e/Q),s=Math.floor(c/Q),a=c-Q*s,r=e-Q*d,w=Math.floor((e-c)/Q),b=d-s-w;
  const X=poly(w-w0+b)<<BigInt(s-s0), Y=b?poly(w-w0)<<BigInt(s-s0):0n;
  for(let v=0;v<P-2;v++){let k=0;for(const j of view){const u=v+j*P;if(u<=r){if(bit(a,r-u))k^=1}else if(bit(a,Q+r-u))k^=2;}
   if(k)R.push({z:(k&1?X:0n)^(k&2?Y:0n),w,s,p:k===3?s+1:s,q:k===1&&b?s+1:"*"})
  }
 }
 return R
}
function brute(A){const P=[];let r=0;for(let x of A)while(x){const k=x.toString(2).length-1;if(P[k])x^=P[k];else{P[k]=x;r++;break}}return r}
function graph(A){
 const S=[];for(const a of A){let e=S.at(-1);if(!e||e.w!==a.w){e={w:a.w,min:a.s,max:a.s,E:[]};S.push(e);}e.E.push([a.p,a.q]);e.max=a.s}
 // Keep empty shells visible by the integer gap of successive live shells.
 const M=new Map(),id=(j,s)=>j+":"+s;
 const root=u=>{if(!M.has(u))M.set(u,u);while(M.get(u)!==u)u=M.get(u);return u};
 function join(a,b){a=root(a);b=root(b);if(a===b)return 0;M.set(a,b);return 1;}
 for(let j=1;j<S.length;j++)if(S[j].w===S[j-1].w+1&&S[j].min===S[j-1].max){const h=S[j].min;join(id(j,"*"),id(j-1,h+1));join(id(j,h),id(j-1,h))}
 let n=0;for(let j=0;j<S.length;j++)for(const [a,b] of S[j].E)n+=join(id(j,a),id(j,b));return n;
}
let seed=12233421;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
let cases=0, strict=null;
for(let i=0;i<20000;i++){
 const Q=rnd(2)?8:16, A=[];let e=rnd(2*Q)-Q,c=rnd(2*Q)-Q;
 for(let j=1+rnd(34);j;j--){A.push([e,c]);const a=1+rnd(Q);e+=a;c+=rnd(a+1)}
 for(const view of [[0],[1],[0,1]]){const R=rows(A,Q,view), r=brute(R.map(a=>a.z));if(graph(R)!==r)throw [A,Q,view,r,graph(R)];cases++;
  let split=0;for(const w of new Set(R.map(x=>x.w)))split+=graph(R.filter(a=>a.w===w));
  if(split>r&&!strict)strict={A,Q,view,r,split};
 }
}
if(cases!==60000||!strict||strict.r!==3||strict.split!==4)throw Error('replay'); console.log({cases,strict});

```
