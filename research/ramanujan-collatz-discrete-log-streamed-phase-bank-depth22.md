# Exact streaming tail bank via a discrete-log seam: depth 22

2026-12-24. Extend [phase-weighted minimum-cost tail sieve](https://github.com/eliottcassidy2000/each-problem/commit/c815bbaa7f6f652f315cc252062f37570cf3222d). This proof gives an exact streamable cross-prefix algorithm without storing the entire deeper endpoint bank. It improves the conditional mass ceiling for the two negative-cycle banks with sufficiently many initial repeats.

At depth b≥3 retain the exact minimal state (p,G,j): reduced endpoint p/2^b, effective cost G, physical exit phase j. Write p ≡ c·3^t mod2^b, where c∈{1,5}, t∈Z/2^(b−2). Fix a suffix length h with 2h<2^(b−2). If suffixes from p,q of counts k,l and affine numerators C,D merge, then

    3^k p + 2^b C = 3^l q + 2^b D.
    k−l = δ, the unique signed circular log difference t_q−t_p in [−h,h].

Thus only nearby same-coset prefixes need testing. Their final cost difference is exactly G_p−G_q−Lδ, independently of the suffixes' arrangement. In particular the direction of any strict dominance between a fixed pair is fixed for the whole short suffix window. When k is chosen, l=k−δ, and

    D = C + (3^k p−3^l q)/2^b.

Precompute all h-step suffix numerators grouped by odd count (at most 2^h records). Each group is injective by the fixed-count parity decoder; hence the boxed candidate D can be checked by a single exact lookup. The elementary interval bound 3^k−2^k <= C <= 2^(h−k)(3^k−2^k) is obtained by putting all odd positions first or last; reject a shifted pair of disjoint numerator ranges before checking literals.

For each parent p, mark only its suffixes that admit a strictly cheaper q. The previously established uniqueness of minimum cost means all unmarked suffixes are the deeper minimal bank. Indeed any previously nonminimal prefix can always be replaced by its cheaper same-depth competitor before applying the same suffix. This method stores the b-depth bank, its order-of-3 indices, and a single reusable 2^h marker array, not the potentially much larger (b+h)-depth bank. It still takes exponential time in the absolute depth. It does not confuse a candidate log match with a physical merge.

## Exact results

|reference|b|h|minimal parents|deep minimal endpoints|weighted numerator|denominator|mass|
|---:|---:|---:|---:|---:|---:|---:|---:|
|−5|16|2|48924|182671|355167|917504|.3871013096|
|−17|16|2|220906|806461|122126036|268304384|.4551771916|
|−5|18|4|182671|2596060|4993489|14680064|.3401544435|
|−17|18|4|806461|10840634|1567220007|4292870144|.3650751023|

The first two replicate the previous exact depth18. The deeper mass bounds persist for d≥22 with the repeat-count hypothesis of the original effective-cost theorem (enough repeats for each requested depth), not for arbitrary positive seeds. At b18,h4 only 878,015 and 6,224,290 literal suffix membership tests are needed after slope, cost, and interval filters. Mass is still bounded below by order d^−1/2; these numbers do not settle its limit.

## Capacity bound without enumerating suffix words

At fixed p,k, every eligible cheaper q with l=k−δ can eliminate at most min(binomial(h,k),binomial(h,l)) of p's suffixes, and zero if the two explicit terminal numerator intervals are disjoint. Hence the positive part of binomial(h,k) minus the sum of those capacities over competitors counts a guaranteed surviving subfamily. At b16,h2 the interval-capacity lower bound is exactly the previously checked depth18 mass for both banks. At b16,h4 it guarantees mass at least 1129866/3670016 and 335116156/1073217536 respectively. This is a one-sided bound (multiple q can attack the same literal suffix); the exact stream above retains the union of named eliminated suffixes instead.

## Reproducible exact stream

```js
function make(c,U,D){const L=U.length,J=[...U].filter(x=>x==="O").length;let m=new Map(),x=c,t=0;function put(m,p,g,j){let old=m.get(p);if(!old||old.g>g)m.set(p,{g,j});else if(old.g===g&&old.j!==j)throw Error("tie")}for(let j=0;j<L;j++){let i=U[j]==="O"?0:1;put(m,i?3*x+1:x,J*(j+1)-L*(t+i),j);x=U[j]==="O"?(3*x+1)/2:x/2;t+=U[j]==="O"?1:0}
for(let d=1;d<D;d++){let z=new Map;for(let [p,{g,j}] of m){put(z,p,g+J,j);put(z,3*p+2**d,g+J-L,j)}m=z}return {m,L,J}}
function run(c,U,b,h){let {m,L}=make(c,U,b),mod=2**b,T=mod/4,logs=new Int32Array(mod),cos=new Int8Array(mod),p=1;if(2*h>=T)throw Error("window");for(let i=0;i<T;i++){logs[p]=i;let q=5*p%mod;logs[q]=i;cos[q]=1;p=3*p%mod}let lists=[Array.from({length:T},()=>[]),Array.from({length:T},()=>[])];for(let [p,{g}] of m){let r=(p%mod+mod)%mod;lists[cos[r]][logs[r]].push({p,g})}
let words=[{c:0,k:0}];for(let t=0;t<h;t++)words=words.flatMap(w=>[{c:w.c,k:w.k},{c:3*w.c+2**t,k:w.k+1}]);let sets=Array.from({length:h+1},()=>new Map);for(let i=0;i<words.length;i++)sets[words[i].k].set(words[i].c,i);let Q=Array.from({length:h+1},(_,k)=>3**k),P=Array.from({length:h+1},(_,k)=>2**k),mass=0,count=0,tests=0,flags=new Uint8Array(words.length);
for(let [p,{g,j}] of m){flags.fill(0);let r=(p%mod+mod)%mod,z=cos[r],i=logs[r],nk=0;for(let delta=-h;delta<=h;delta++){for(let q of lists[z][(i+delta+T)%T]){if(q.p===p||g<=q.g+L*delta)continue;for(let k=Math.max(0,delta);k<=Math.min(h,h+delta);k++){let l=k-delta;let shift=(Q[k]*p-Q[l]*q.p)/mod;if(!Number.isInteger(shift))throw Error("residue");let lo=Q[k]-P[k],hi=2**(h-k)*lo,lo2=Q[l]-P[l],hi2=2**(h-l)*lo2;if(lo+shift>hi2||hi+shift<lo2)continue;
for(let [C,idx] of sets[k])if(!flags[idx]){tests++;if(sets[l].has(C+shift)){flags[idx]=1;nk++;}}}}}let alive=words.length-nk;count+=alive;mass+=alive*2**(L-j-1)}return{c,b,h,parents:m.size,count,mass,den:(2**L-1)*2**(b+h-1),literalTests:tests}}
for(let [c,U] of [[-5,"OOE"],[-17,"OOOOEOOOEEE"]])for(let [b,h] of [[16,2],[18,4]])console.log(run(c,U,b,h));
```

All arithmetic in this replay is exact integer binary64 at b≤18,h≤4 (including scaled endpoint shifts, and all displayed masses below 2^53). The same kernel at greater heights should use BigInt when necessary. Archive lenses: [seventeen and generators](https://github.com/eliottcassidy2000/math/commit/70eba323f25df04a74927e248e9a21754b98296f), [folded-cube rigidity](https://github.com/eliottcassidy2000/math/commit/8e373952a59a81d1334814aafef25bf17d232b8d), [named phase weights](https://github.com/eliottcassidy2000/math/commit/b2e2e2126eac0fc6efdca32bd661b71a5f4f662f). A compatible cyclic log address must be supplemented by exact endpoint and cost; it is not by itself a certificate of ordinary Collatz descent.
