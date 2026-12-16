# Double-Gewirtz reshuffle rank is at least 136 over the rationals

**Conditional on a Moore edge marked by two Gewirtz graphs.** The real/rational argument does not supersede the separate all-characteristic bound. It does not decide existence.

## Any nonpersistent strip occurs in at most four row stars

A five-subset of the 56 slots has pointwise stabilizer of order at most four in the full Gewirtz group (exact replay below). Now suppose a matching strip P occurs in at least five row stars but does not persist. Choose five rows where it does occur. Every column address (a,P(a)) on P gives a row-side Gewirtz automorphism. These 56 automorphisms agree on the five chosen rows. After normalizing by one, they lie in the pointwise stabilizer of the five rows, so there are at most four distinct automorphisms among them.

On a row star where P is absent, however, P meets at least eight of the available strips by the [fixed-set cover lemma](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md). Those eight strips go to different rows from that star, so the corresponding addresses on P must give at least eight distinct row-side automorphisms. This proves the four-star cap. It holds on the transpose too.

## Remove persistent blocks and bound the centered Gram matrix

Let m≤36 be the [number of persistent colors](https://github.com/eliottcassidy2000/math/blob/b1fb9ed0da3d8f3aa033c14a48fd8bcf3955bffe/research/moore57-double-gewirtz-rank-at-least-65-saturating-mark-budgets.md), and delete their independent all-ones blocks of size 56. The remaining reshuffle matrix D₀ has N=56(55−m) rows and columns and all row and column sums are 56. Its Gram matrix G=D₀D₀ᵀ has trace 56N and eigenvalue 3136 on the constant vector.

Fix a row strip P of D₀. If a row star contains P it contributes 56² to the squared sum of that row's Gram entries. At most four stars do. In an absent star the overlaps partition 56 into agreement sizes in {1,2,4,6,8,14}, with at most one size fourteen. This comes from the pairwise intersecting fourteen-point fixed sets, after normalizing P to the identity. The sum of their squares is at most 520: the largest possible upper distribution, even allowing any real parts up to eight besides the fourteen, is 14,8,8,8,8,8,2; without fourteen the upper bound is 448. Hence
```
tr(G²) ≤ N [4·3136 + 52·520] = 39584N.
rank(D₀) ≥ 1 + ceil((56N−3136)² / (39584N−3136²)).
```
The second line is Cauchy–Schwarz on the other nonzero real eigenvalues, with the one known constant eigenvalue removed. Add the m independent persistent blocks. Exact arithmetic for all 0≤m≤36 gives a minimum of **136**, at m=36. Also if m≤34 the same test gives rank ≥143. Thus ranks 136–142, if any are attained, require m=36 (the separate persistence calculation excludes m=35), so their undirected overlap is 2,900. None of those ranks is shown feasible.

## Replay of the stabilizer and scalar bound

The group is the full 80,640-element action used in the [named Gewirtz census](https://github.com/eliottcassidy2000/math/blob/624d7074597ccb46e6021f56b8b7d49330ff2900/research/moore57-gewirtz-derangement-pencil-and-thirteen-overlaps.md). Enumerate only five-subsets fixed by some nonidentity element. Every unseen subset has trivial stabilizer. The two nontrivial sizes are 2 and 4, with counts 237,216 and 7,560.

```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");
let mark;
for(let b=1;b<n;b++){
  const orb=new Set(all.map(p=>n*p[0]+p[b]));
  if(orb.size===560){mark=orb;break;}
}
if(!mark) throw Error("missing mark");
let sizes=new Map;
for(const p of all){
  const A=id.filter(i=>p[i]===i);
  if(A.length===n || A.length<5)continue;
  function count(j,left,bits){
    if(!left){sizes.set(bits,(sizes.get(bits)||1)+1);return;}
    for(let i=j;i<=A.length-left;i++)count(i+1,left-1,bits|(1n<<BigInt(A[i])));
  }
  count(0,5,0n);
}
const hist={};
for(const k of sizes.values())hist[k]=(hist[k]||0)+1;
if(JSON.stringify(hist)!==JSON.stringify({2:237216,4:7560}))throw Error(JSON.stringify(hist));
let best=Infinity,best34=Infinity;
for(let m=0;m<=36;m++){
  const N=56*(55-m), t=3136;
  const b=(56*N-t)**2, d=39584*N-t*t;
  const r=m+1+Math.floor((b+d-1)/d);
  best=Math.min(best,r);
  if(m<=34)best34=Math.min(best34,r);
}
if(best!==136||best34!==143)throw Error([best,best34]);
```
