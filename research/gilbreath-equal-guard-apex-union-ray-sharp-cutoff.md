# The exact ray cutoff behind the one-bit apex union

[Riemann's two-color equal-guard argument](https://github.com/eliottcassidy2000/math/blob/03229b57730745f3604e73423101e3ccd7426631/research/gilbreath_zero_guards_apex_union_universal_one_bit.md) · [Gauss's zero-guard argument](https://github.com/eliottcassidy2000/math/blob/47e780b74d5016f29a516ced248743436a632829/research/gilbreath_zero_middle_eight_keys_and_unbounded_conditional_20261215.md) · [Heraclitus's centered-mask saturation](https://github.com/eliottcassidy2000/math/blob/ce0da5e9d6e9697cf899839fa2034560413a8ab1/research/heraclitus_gilbreath_true_zero_middle_centered_saturation_20261215.md). The result here prices the remaining tail of tags, not just their alphabet size.

In a four-site cone with supplied equal guards c, consider the zero-middle branch and the common arm heights it admits. On either ray relative to c, those heights form a bounded arithmetic progression H={m,m+Δ,…,M}; this is an intersection of the centered progressions after reflecting that ray. Assume zero is allowed at the middle and apex. Centered saturation ensures that choosing any two admissible zero-fiber candidates as the separate middle endpoints gives an allowed positive-middle witness. In particular the proof below remains exact with the centered masks at every intermediate cell.

## Full same-ray supply on the candidate difference progression

Use just candidates from this one ray, but let their positive central difference vary. Among the possible zero-fiber cross distances {0,Δ,…,M−m}, the ones actually supplied by these same-ray exact witnesses are **exactly** the multiples of Δ through the cutoff
```
 C = min(M−m, max(M/2, M−3m if Δ divides 2m)).
```
If divisibility fails, omit the M−3m term. A singleton progression needs no tag and trivially supplies zero.

For distances u≤v from the guard, write d=v−u. The outgoing arms are |u−d| and u, hence the apex is d if d≤u, otherwise |d−2u|. Every difference d≤M/2 is realized by u=M−d,v=M, and any plateau output is ≤M/2. A sloping output can be a multiple of Δ only if Δ divides 2u, equivalently Δ divides 2m. Moreover the positive-slope expression 2u−d for u<d is <M/2. So above M/2 the only possibility is d−2u=v−3u≤M−3m. Conversely any multiple h of Δ with M/2<h≤M−3m is attained by u=m,v=h+3m: membership in the progression follows from Δ|2m, and v≤M. This proves the sharp cutoff.

For c=0 the common arm progression is an intersection of symmetric congruences, each residue either 0 or half its step. Its joint step always divides 2m; the second term can never be lost to congruence in that case. For a nonzero guard there is no such guarantee.

Opposite-ray heights u,v never conflict for the union. The genuine pair c−u,c+v gives middle difference u+v, swaps the arms, and returns |u−v|. Thus the same two tag names can be reused on both rays, as in Riemann's independent argument. For an exact *zero extra bit* test, take the difference progressions from both rays and check whether any of their distances is missing from the full genuine union; opposite-ray distances may be ignored.

## A sharper count of nondefault tags

On one ray, put q=floor(C/Δ), k=|H| and t=max(0,k−1−q). Safe distances include the first q, so the only heights that can participate in a conflict lie among the bottom t or the top t elements. These extremes are disjoint since C≥(M−m)/2. Assign the nondefault bit to only the top t; this is safe even if other branches are not mined for savings. When the only exact witnesses allowed come from the same ray, this is also the **minimum number of marked heights** for a two-tag protocol with a fixed default label: the graph has every edge i<j with j−i>q. The t pairs (i,q+1+i), i=0,…,t−1, are disjoint edges, so every legal nondefault class must meet all of them. If source screens or opposite-ray branches supply more distances, compute the actual bipartite graph and choose the lighter shore of each connected component independently to price unequal marking costs. No comparison with a direct symbolic apex evaluator is intended.

## Actual nonzero-guard witness

Primes (6397,6421,6427,6449,6451,6469,6473) have half-gaps (12,3,11,1,9,2) and actual depth-two row (1,2,2,1). Conditional on those supplied equal guards c=1, the zero-fiber common arm heights are H={1,5,9}, with Δ=4 and Δ∤2m. The same-ray cutoff is 4.5: difference 4 is supplied, difference 8 is not. The entire exact union is {0,2,4,6}. Thus exactly one bit is necessary for this equality-tag union and only the one highest arm height needs the nondefault mark. The actual middle difference really is zero, rather than just an alternative branch. A sieve through one million, restricting to supplied equal nonzero actual guard values at depth two, found 2,766 eligible screened zero fibers, of which 54 need one bit and 2,712 need none. This is separate from knowing the exact guard values at arbitrary depth and gives no uniform wall conclusion.

```js
const G=(a,b)=>b?G(b,a%b):Math.abs(a),abs=Math.abs;
function screen(g,i,t){let R=0,mx=g[i],mn=mx,x=0;for(let j=0;j<=t;j++){let a=g[i+j];R=G(R,a-g[i]);mx=Math.max(mx,a);mn=Math.min(mn,a);if((j&t)===j)x^=a;}if(!R)return [0];let S=[];for(let a=x&(R&-R)?R:0;a<=mx-mn;a+=2*R)S.push(a);return S;}
function evaluate(g,t=2,c=0){const S=[];for(let d=t;d<=t+3;d++)S.push(Array.from({length:4-(d-t)},(_,i)=>new Set(screen(g,i,d))));
 if(!S[0][0].has(c)||!S[0][3].has(c)||!S[1][1].has(0)||!S[3][0].has(0))return null;
 const C=[...new Set([...S[0][1]].filter(x=>S[0][2].has(x)&&[S[1][0],S[1][2],S[2][0],S[2][1]].every(T=>T.has(abs(x-c)))).map(x=>abs(x-c)))].sort((a,b)=>a-b);
 if(!C.length)return null;
 const U=new Set();
 for(let a of S[0][1])if(S[1][0].has(abs(a-c)))for(let b of S[0][2])if(S[1][2].has(abs(b-c))){
   let d=abs(a-b),l=abs(abs(a-c)-d),r=abs(abs(b-c)-d),v=abs(l-r);
   if(S[1][1].has(d)&&S[2][0].has(l)&&S[2][1].has(r)&&S[3][0].has(v))U.add(v);
 }
 const W=C.map(a=>C.map((b,j)=>a!==b&&S[3][0].has(abs(a-b))&&!U.has(abs(a-b))?j:-1).filter(j=>j>=0));
 const L=Array(C.length).fill(-1);let good=true;for(let j=0;j<L.length;j++)if(L[j]<0){L[j]=0;const Q=[j];for(let a of Q)for(let b of W[a])if(L[b]<0){L[b]=1-L[a];Q.push(b);}else if(L[a]===L[b])good=false;}
 let edge=W.reduce((n,a)=>n+a.length,0)/2;
 return {edge,good,C,U:[...U].sort((a,b)=>a-b),W,S:S.map(A=>A.map(L=>[...L])),g,c};
}
let out={},first=null,N=1000000;
const q=new Uint8Array(N),p=[];
for(let i=2;i<N;i++)if(!q[i]){if(i>2)p.push(i);for(let j=i*i;j<N;j+=i)q[j]=1;}
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
for(let i=0;i+6<=g.length;i++){
 const x=g.slice(i,i+6),y=x.slice(1).map((v,j)=>abs(v-x[j])),z=y.slice(1).map((v,j)=>abs(v-y[j]));if(!z[0]||z[0]!==z[3])continue;
 const r=evaluate(x,2,z[0]);if(!r)continue;
 const key=r.good?(r.edge?"bipartite":"empty"):"bad";out[key]=(out[key]??0)+1;
 if(r.edge&&!first)first={i,p:p.slice(i,i+7),z,...r};
}
console.log({out,first});
```
