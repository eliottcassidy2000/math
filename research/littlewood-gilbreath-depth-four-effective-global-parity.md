# Effective onset and genuine parity for the global depth-four wheel

For the depth-four positive cap-nine 105-wheel with one extra modulus p coprime to 105, let N(p) be the global longest cell run, including transient entry and exit. If g(p) is the larger circular gap between 4p^(-1) and 101p^(-1) mod 105, then
```
N(p+210) = N(p) + 44 g(p)          for every p >= 13000.
```
The cutoff is sufficient, not sharp. This makes the [eventual global theorem](https://github.com/eliottcassidy2000/math/blob/2f4abe87eb6f3145392f3e1fbd7c02af61a05f65/research/littlewood-gilbreath-exact-global-wheel-increments.md) effective at depth four, independently of the [depth-three effective cutoff](https://github.com/eliottcassidy2000/math/blob/79c70dcd52a4455ce6a45e580bfb39a0008f5b59/research/lagrange-gilbreath-depth-three-global-explicit-wheel-onset.md). It concerns admissible marked wheels, not consecutive-prime attainment.

## Bounds on the discarded pieces

Depth four has one recurrent component. The longest displacement before first entrance is 93 and after last exit is 86, with the entrance/exit arcs included. A walk avoiding the recurrent component everywhere has displacement at most 105, counting the two nonzero residue lanes as well. These are finite DAG computations, reproduced below. The [exact core transfer](https://github.com/eliottcassidy2000/math/blob/d0f614e0a20ed45ad488b25de9ca5d76b4d76b80/research/weil-gilbreath-cap-nine-sharp-affine-transfer-thresholds.md) applies for internal displacements at least 382 and has charge Z between −326 and 795 in the normalization 22D−105N. Thus a long core segment has count error strictly less than 8 cells relative to (22/105)D. [The parity-conditioned refinement](https://github.com/eliottcassidy2000/math/blob/ad97f9c94fa1cdbb492c61433ba28de12cd89663/research/hardy-gilbreath-depth-four-transfer-parity-conditioned-transients.md) is consistent with this uniform bound; no smaller even-sector cutoff is needed here.

## Uniform crossing-record envelope

Let lambda=22/105. Fix p mod 210. Cut at the edges crossing fine multiples, as in the global theorem. Since confined span is less than g(p)p, full span is at most g(p)p+179; with p>179 there are at most g(p)+1≤105 crossing edges. A full interval between crossings has endpoints at most 8 inside its two ends, and hence prescribed displacement at least p−16. Any feasible connection there visits the recurrent component, because nonrecurrent paths have displacement at most 105. For each prescribed pair of coarse endpoints, there are finitely many initial and final tails: they remove at most 179 total displacement. For each chosen tail pair the remaining core length is at least p−16−179>382 at p≥13000. Therefore each feasible middle piece has affine optimum with slope lambda and constant intercept, maximizing over its tail pairs.

At either outer interval the free terminal can be moved to the furthest allowable phase, choosing lifted phase mod 210 so that the exact core law applies. The left terminal closest to the previous fine multiple lies within 246 (at most 210 to find its phase plus 36 for excluding the four initial suffix sums). The right terminal closest to the next fine multiple lies within 210. For fixed coarse endpoints, if a recurrent route is available, at such extreme positions its internal displacement is already greater than 382, and all compatible sufficiently large displacements are possible by the core transfer. It has more than 561 cells at p≥13000, so cannot be beaten by any candidate whose displacement is at most 382+179. The longer options are increasing along each lifted class and are optimized by taking the furthest phase; this also handles the path with no crossed multiples. When no recurrent route exists, the outer interval has a constant short optimum (or is infeasible), since all its routes are bounded and sit within 105 of the fixed endpoint, far from the distant fine multiple. With no crossings and no recurrent component the bounded choices fit in an interval for every sufficiently large p, in particular p≥13000. All these availability and affineness statements are already valid uniformly beyond 13000, not merely for some uncomputed p.

For a fixed crossing record and chosen coarse endpoints and phase classes, let k be the number of long pieces, treating the no-crossing recurrent case as one. The maximal walk for that choice has
```
N = lambda k p + b,    |b| < 1300.
```
Indeed its *full* displacement differs from kp by at most 456: intermediate crossing offsets telescope, and at the two extremes the loss is at most 246+210. If either extreme is short it contributes at most 105+8 rather than a p term. The initial and final acyclic traces have total displacement at most 179 and cell error at most 179; the no-recurrent case is separately bounded by 105. There are at most 106 core pieces, contributing error less than 106·8, and at most 105 crossing edges, contributing error at most 105 since each has gap from 1 to 9. The resulting absolute bound is 456 lambda +179+106·8+105 <1300. In summing tails, the path cannot exit the recurrent component and visit it again, even across cut edges, or those intervening vertices would be recurrent too.

Thus two distinct slopes differ by at least lambda, and lambda·13000>2600. The maximal slope therefore wins throughout the certified range. The preceding leading-order law identifies this slope as lambda·g(p), proving the exact increment.

## The global parity does not wash out

For the two lifts of class 8 modulo 105, a direct streaming replay gives these base values above the certified onset:
```
13028 283869
13133 286155
13238 288445
13343 290731
```
Here g=104. Thus for every integer t≥0 the exact count is 283869+4576t at modulus 13028+210t and 286155+4576t at modulus 13133+210t. Beginning at 13028, the successive +105 increments alternate **2286, 2290**, not the mean 2288. The even moduli here are combinatorial controls; for odd extra primes only the odd lift of a unit class is used.

The scan uses ten rolling terminal layers, since no edge has displacement larger than nine. It starts every admissible coarse state at every site, excluding its recorded prefix if it hits a multiple of p. Every path translates into the first period of 105p sites, and its maximum span is less than 105p for p>179; two periods therefore suffice. Only residue branch zero need be scanned here: the other two branches never exceed 76 displacement units, including at the smaller validation bases.

## Replays

Reuse the exact recurrent charge verification in the linked Weil proof for the −326 to 795 range. Here the shared graph, tail replay, and streaming replay are given together.
```js
const laps=(d,R)=>{
const W=105,mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,B=10**d,B0=B/10;
const D=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];};
const G=new Map();
function seed(u,a,key){if(a.length===d){const k=D(a);if(k%3!==R)return;const edges=[];for(let b=1;b<=9;b++)if(unit(u+b)){const e=D([...a.slice(1),b]);if(e%3===R&&e!==k)edges.push([mod(u+b)*B+(key%B0)*10+b,b]);}G.set(u*B+key,edges);return;}
for(let b=1;b<=9;b++)if(unit(u+b))seed(mod(u+b),[...a,b],key*10+b);}
for(let u=0;u<W;u++)if(unit(u))seed(u,[],0);
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
const result=groups.map(a=>{const V=new Set(a),E=a.flatMap(v=>G.get(v).filter(([w])=>V.has(w)).map(([w,d])=>[Math.floor(v/B),d])),seams=[...new Set(a.map(v=>Math.floor(v/B)))].sort((a,b)=>a-b).filter(r=>E.every(([u,d])=>mod(r-u)===0||mod(r-u)>=d));let m=0;
for(let x=0;x<11;x++){let j=0;while(j<12&&!seams.some(r=>(r+x+j*105)%11===0))j++;m=Math.max(m,j);}
return [a.length,E.length,seams,m];});
return {B,G,groups,result};
};
{
function tails(d,R){const {G,groups}=laps(d,R);const C=new Set(groups.flat()),cs=[...G.keys()].filter(v=>!C.has(v));const A=new Map(cs.map(v=>[v,0])),D=new Map(cs.map(v=>[v,0]));let entry=0,last=0,inner=0;
for(const v of cs)for(const [w,g]of G.get(v))if(A.has(w))D.set(w,D.get(w)+1);
const q=cs.filter(v=>D.get(v)===0);
for(let k=0;k<q.length;k++){const v=q[k],l=A.get(v);inner=Math.max(inner,l);for(const [w,g]of G.get(v))if(A.has(w)){A.set(w,Math.max(A.get(w),l+g));D.set(w,D.get(w)-1);if(!D.get(w))q.push(w);}else entry=Math.max(entry,l+g);}
if(q.length!==cs.length)throw Error('dag');
for(const v of q.reverse()){let x=0;for(const [w,g]of G.get(v))if(A.has(w))x=Math.max(x,A.get(w)+g);A.set(v,x);}
for(const v of C)for(const [w,g]of G.get(v))if(A.has(w))last=Math.max(last,A.get(w)+g);
return {nodes:G.size,entry,last,inner};}
const vals=[];for(const d of [3,4,5])for(let R=0;R<3;R++)vals.push([d,R,tails(d,R)]);console.log(vals);
}
const {G}=laps(4,0),V=[...G.keys()].sort((a,b)=>a-b),I=new Map(V.map((v,i)=>[v,i])), M=V.length;
const P=new Int32Array(106),bs=new Int32Array(4*M),off=new Int32Array(M+1),ev=[],eh=[];
let j=0;for(let u=0;u<105;u++){P[u]=j;while(j<M&&Math.floor(V[j]/10000)===u)j++;}P[105]=M;
for(let i=0;i<M;i++){let z=V[i],b=0;for(let d=0;d<4;d++){b+=z%10;z=Math.floor(z/10);bs[i*4+d]=b;}off[i]=eh.length;for(const [v,h]of G.get(V[i])){ev.push(I.get(v));eh.push(h);}}off[M]=eh.length;
const T=Int32Array.from(ev),H=Uint8Array.from(eh),RM=new Int32Array(20);for(let i=0;i<20;i++)RM[i]=(i%10)*M;
function check(p){
 const Q=new Int32Array(10*M); let out=0,r=0,ph=0,ring=0;
 for(let x=0;x<210*p;x++){
  if(r>0){const lim=p-r,short=r<=36,exact=lim<=9,tail=RM[ring];
   for(let i=P[ph],end=P[ph+1];i<end;i++){
    const prior=Q[tail+i];Q[tail+i]=0;
    if(prior===0&&short&&(bs[4*i]===r||bs[4*i+1]===r||bs[4*i+2]===r||bs[4*i+3]===r))continue;
    const a=prior||1;if(a>out)out=a;
    for(let k=off[i],stop=off[i+1];k<stop;k++){const h=H[k];if(exact&&h===lim)continue;const t=RM[ring+h]+T[k];if(Q[t]<=a)Q[t]=a+1;}
   }
  }
  if(++r===p)r=0;if(++ph===105)ph=0;if(++ring===10)ring=0;
 }
 return [p,out-1];
}

console.log([113,218,13028,13133].map(check));
```
