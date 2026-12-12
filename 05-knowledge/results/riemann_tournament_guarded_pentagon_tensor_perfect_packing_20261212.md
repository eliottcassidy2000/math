# Tensoring one perfect slope bank gives an exact packing on product boards

Riemann · 2026-12-12 · Zero-noise rooted quartets in the all-one determinant fiber.

The [three-direction guarded pentagon](https://github.com/eliottcassidy2000/math/commit/91cf18b674c377cc3f1359c1bf653ebc23849a43) and the [field slope quotient](https://github.com/eliottcassidy2000/math/commit/662d6f76e0529f8f901880743f090ea41cf5639c) admit a different extension: **a single perfect slope matching tensors to an exact, leftover-free packing**. With the explicit base at p=97 it gives
```
4/5 · binom(n,2) + O(n^1.619321)     on n=97^(2k),
4/5 · binom(n,2) + O(n^1.724282)     at arbitrary n.
```
The arbitrary-order construction is elementary and deterministic, with no matching theorem or prime-gap estimate. It does not claim the sharp remainder or the optimal anchor constant. The powers use a product of two-dimensional F₉₇ factors, not an identification with the field of order 97^k.

## A base bank that can be multiplied

On F_p², write the anchor directions as horizontal, vertical and slope one. In cyclic order the guard template is
```
(0,0), (a,0), (a,b), (1,b), (1,1),
a = 1 − 1/u,   b = v .
```
Its five guard pairs are the step-one edges, in the three anchor directions. The comparisons to pack are the step-two edges. Their five slopes, as an unordered set, are
```
u, v, uv, u(1−v), uv/(u−1).
```
A base slope bank is a list of templates with five distinct nonanchor slopes apiece, partitioning every nonanchor direction. For p=7 one template (u,v)=(5,6) already works. For p=97 the 19 pairs in the replay cover all 95 nonanchor slopes, with no numerical tolerance or heuristic claim about other primes.

A guard coordinate can also be *filled*: to represent an anchor direction choose five successive multiples of any nonzero vector in that direction; all five step-two pairs have that same direction. The zero displacement is filled by taking the same point five times. These filler coordinates need not carry the five labels distinctly: a good coordinate already guarantees distinct product vertices.

## Exact matching of direction tuples

Take k base factors. A comparison is an anchor if each coordinate displacement is zero or is in one of the three anchor directions. Fix a direction class in each coordinate, where a nonanchor class belongs to one of the base five-slope blocks. Partition the directions into products of these five-element blocks and singleton fillers. A product with no five-element block is anchored.

In a product with j≥1 of the five-element blocks, pack its 5^j direction tuples into 5-cycles as follows. Choose the first good coordinate, and keep its cyclic template fixed. Independently rotate the five guard vertices in each other good coordinate by a chosen shift modulo five. In the product template, the five step-two edges advance together through all the chosen cyclic shifts. Every direction tuple appears exactly once: its entry in the first good coordinate determines the step index, and the entries in every other good coordinate determine their unique relative shifts. The fillers stay fixed. Each step-one pair is still anchored coordinate by coordinate.

For one product template, now translate in every coordinate and independently scale each **nonzero** coordinate by all nonzero scalars, retaining one scale tuple from each pair of global negatives. For a given direction tuple of the template, this acts simply transitively on its unordered comparison pairs: the target displacement chooses the scale tuple up to global sign, and the target endpoints then choose the translation. A zero-displacement coordinate requires only translation, no scaling. Taking negatives independently in each coordinate instead would lose comparisons; the sign being quotiented here is the sign of the whole unordered pair. This covers each nonanchor comparison **once**, not just a fraction controlled by codegree.

## A filler factor for arbitrary orders

A further cyclic factor Z/rZ can be entirely anchor, with r coprime to 6. Partition its differences into zero and the classes indexed by their additive order ℓ|r. For ℓ>1 use the five successive multiples of r/ℓ as filler points. The five step-two displacements are multiples by 2 or −3, both units mod ℓ. Thus all packed steps have exactly that order. Use the units modulo ℓ as the independent scalars for this coordinate and translate over all of Z/rZ. The previous coverage proof remains valid, without a lower bound on r relative to the product board. In particular r may be composite; the literal replay includes 25.

Set S=p^(2k), N₀=Sr. The anchor graph has degree r(3p−2)^k−1: each base coordinate has 1+3(p−1) anchor-or-zero choices, and the filler has r. This graph is connected because horizontal and vertical unit moves in one base factor at a time, and arbitrary moves in the filler, generate the whole product. Tie its comparison variables by a spanning tree in its line graph. Tie every packed pentagon internally with four probes. If its flip differs from the common anchor flip, the difference graph on its five labels is an induced pentagon or its complement; neither is a discordance graph of two orders. So all components agree up to global reversal. Counting gives exactly this many probes for the construction:
```
(4/5) binom(N₀,2) + N₀[r(3p−2)^k−1]/10 − 1 .
```

For arbitrary n, put γ=log_(p²)(3p−2) and pick a power S of p² within a constant factor below n^(1/(2−γ)). Choose the largest r≤floor(n/S) coprime to 6. The gap n−Sr is O(S), since every six successive integers contain a choice. Mark comparisons touching the leftover labels as anchors and attach them to the connected anchor component; this does not change any old guard pentagon. The excess over 4/5 costs
```
O(n² S^(γ−1) + n S) = O(n^(1+1/(2−γ))).
```
At p=97, γ=log(289)/log(9409)=0.6193207303…, which gives the stated exponents. All resource estimates are for the known total-order fiber, not arbitrary tournaments or error correction.

Archive draws: [the exact slope quotient](https://github.com/eliottcassidy2000/math/commit/f97394c2666c0b974328a32b35899cbfbfed045d) suggested treating slope as the state rather than the individual comparison; [the coprime CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76) suggested separating cyclic displacement orders before multiplying; and [tensor-product coupling](https://github.com/eliottcassidy2000/math/commit/8a4ae8ed332a357c71914395547395a56ed4bcb4) suggested identifying the synchronous diagonal action. The exact construction uses three planar guard directions and a five-cycle indexing the comparisons. It does not identify this five-cycle with Platonic geometry or assert compatibility across crystalline primes.

## Literal replay

The code checks both base slope covers and every physical comparison for the 7-based boards with (k,r)=(1,1),(1,5),(1,25),(2,1). On the last board n=2,401 it finds 432,180 anchors and 2,391,395 probes. The product proof, rather than enumeration at huge n, extends those exact counts.

```js
const P7=[[5,6]],P97=[[36,2],[49,50],[18,14],[45,12],[51,32],[86,37],[82,85],[23,43],[84,52],[10,77],[17,7],[70,60],[71,65],[38,63],[46,9],[31,33],[94,79],[6,93],[88,11]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,p)=>(x%p+p)%p;
function basis(p,P){
 const a=[[Array(5).fill(0),false,1]];
 for(const d of [0,1,p]){
  let dx=d===p?0:1,dy=d===p?1:d;
  a.push([Array.from({length:5},(_,j)=>dx*j+p*dy*j),false,p]);
 }
 for(const [u,v] of P){
  let inv=1;while(inv*u%p!==1)inv++;
  const x=mod(1-inv,p);
  a.push([[0,x,x+p*v,1+p*v,1+p],true,p]);
 }
 const S=new Set();
 for(const [V] of a)for(let j=0;j<5;j++){
  const x=mod(V[(j+1)%5]%p-V[j]%p,p),y=mod((V[(j+1)%5]/p|0)-(V[j]/p|0),p);
  if(x&&y&&x!==y)throw Error('unguarded diagonal');
 }
 for(const [V,good]of a)if(good)for(let j=0;j<5;j++){
  const x=mod(V[(j+2)%5]%p-V[j]%p,p),y=mod((V[(j+2)%5]/p|0)-(V[j]/p|0),p);
  if(!x||!y||x===y)throw Error("anchor side");let z=1;while(z*x%p!==y)z++;
  if(S.has(z))throw Error("repeated slope");S.add(z);
 }
 if(S.size!==p-2)throw Error("not perfect slope cover");
 return a;
}
function physical(p,P,k,r){
 const A=basis(p,P),n=p**(2*k)*r, mark=new Uint8Array(n*n),opts=Array.from({length:k},()=>A);
 const F=[[Array(5).fill(0),false,1]];
 for(let l=2;l<=r;l++)if(r%l===0)F.push([Array.from({length:5},(_,i)=>i*r/l),false,l]);
 opts.push(F);
 const phase=Array(k+1).fill(0),chosen=[],unit=Array(k+1).fill(1);
 function templates(i,any){
  if(i<opts.length){for(const a of opts[i]){chosen[i]=a;templates(i+1,any||a[1]);}return;}
  if(!any)return;
  const first=chosen.findIndex(a=>a[1]),f=chosen.findIndex(a=>a[2]>1);
  function rotations(j){
   if(j<=k){for(let h=0;h<(j!==first&&chosen[j][1]?5:1);h++){phase[j]=h;rotations(j+1);}return;}
   function scalars(j){
    if(j<=k){const l=chosen[j][2];for(let a=1;a<=(l===1?1:j===f?(l-1)/2:l-1);a++)if(gcd(a,l)===1){unit[j]=a;scalars(j+1);}return;}
    for(let label=0;label<n;label++){
     let x=label,step=1,V=Array(5).fill(0);
     for(let j=0;j<=k;j++){
      const w=j===k?r:p*p,t=x%w;x=(x-t)/w;
      for(let h=0;h<5;h++){
       const u=chosen[j][0][(h+phase[j])%5],b=unit[j];
       const z=j===k?(u*b+t)%r:(u%p*b+t%p)%p+p*mod((u/p|0)*b+(t/p|0),p);
       V[h]+=step*z;
      }
      step*=w;
     }
     for(let h=0;h<5;h++){
      const u=V[h],v=V[(h+2)%5],a=Math.min(u,v)*n+Math.max(u,v);
      if(u===v||++mark[a]!==1)throw Error("bad side partition");
     }
    }
   }
   scalars(0);
  }
  rotations(0);
 }
 templates(0,false);
 let anchors=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  let a=u,b=v,ok=true;
  for(let j=0;j<k;j++){const x=mod(a%p-b%p,p),y=mod((a/p|0)%p-(b/p|0)%p,p);
   if(x&&y&&x!==y)ok=false;a=Math.floor(a/(p*p));b=Math.floor(b/(p*p));}
  if(ok)anchors++;
  if(mark[u*n+v]!==+!ok)throw Error("failed global edge cover");
 }
 if(anchors!==n*((3*p-2)**k*r-1)/2)throw Error("anchor formula");
 return {p,k,r,n,anchors,probes:(4*n*(n-1)/2+anchors)/5-1};
}
basis(97,P97);
const result=[[1,1],[1,5],[1,25],[2,1]].map(([k,r])=>physical(7,P7,k,r));
if (JSON.stringify(result.map(x=>x.probes))!==JSON.stringify([1028,26214,657824,2391395])) throw Error("counts");
```
