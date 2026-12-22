# Two reversed matching edges realized on actual consecutive primes: sharp span 52

**PROVED / finite exact witnesses.** The [perfect-matching erasure model](https://github.com/eliottcassidy2000/abstract-structures/blob/51f68bd6bc3d58f1f450b44409fb7a2a6e5f885b/abstract-concepts/gilbreath-matching-reversal-erasure-capacity.md) on a four-site path has clean cost 4 and one-erasure cost 10. Both costs are now forced on actual six-consecutive-prime windows, including all allowed phase/tape pairs. This is distinct from [Euclid's 66-span reversed star](https://github.com/eliottcassidy2000/math/blob/a828b4478343d17d70489c04d995d296b00498e2/research/euclid-gilbreath-66-span-prime-reversed-star-apex-phase-obstruction.md) and [Hardy's independent product cube](https://github.com/eliottcassidy2000/math/blob/12bd79a2643f5cd3ac2c435a80c9c59b206f3153/research/hardy-gilbreath-independent-phase-product-actual-prime-cube.md).

## Two minimal templates

Use six ordered slots
```
A: 0, {6,18}, {22,24}, 30, 40, {46,52}
B: 0, {6,18}, {22,24}, 30, 40, {48,52}.
```
The fixed offsets cover residue 0 modulo 5 and residues 0,2,5 modulo 7. On the four remaining residues label 1,2,3,4 modulo 5, and identify them with 4,3,6,1 respectively modulo 7. The first two toggles reverse the disjoint edges 1−3 and 2−4. The final toggle is the common bridge 1−2 in A, 3−2 in B, hence each graph is a path with the end edges flipped. The 8 binary tapes are all admissible: explicit mod-3 check, even offsets, and tree-hole constraints mod 5,7; primes at least 11 cannot be filled by six offsets.

For both templates every one of the 16 allowed tape/phase pairs modulo 35 occurs among six consecutive primes. The index is least significant bit first, choosing the larger offset when bit=1. Each table entry is phase:first prime. The half-gap apex is the fourth iterated absolute difference at the single final cell.

| Tape | Apex A | Actual phase:start A | Apex B | Actual phase:start B |
|---:|---:|---|---:|---|
| 0 | 0 | 11:3841261, 32:151477 | 1 | 11:6610111, 31:4215781 |
| 1 | 4 | 1:2629621, 11:205111 | 3 | 4:489409, 11:281971 |
| 2 | 0 | 13:36973, 27:1185337 | 1 | 3:745993, 13:503383 |
| 3 | 2 | 8:655243, 13:1063873 | 3 | 13:146173, 34:127819 |
| 4 | 1 | 17:44887, 31:1170781 | 1 | 17:44887, 31:1170781 |
| 5 | 3 | 1:3195571, 29:577879 | 3 | 1:3195571, 29:577879 |
| 6 | 1 | 17:51607, 27:1213057 | 1 | 17:51607, 27:1213057 |
| 7 | 3 | 29:2939119, 34:1298989 | 3 | 29:2939119, 34:1298989 |

Largest first prime used is 6,610,111. Every interval in the table is verified by literal integer trial division; no conditional prime-tuple input.

## Exact cover and extra information

In A the phase eligibility graph (vertices are phases, edges are tapes) is two disjoint five-vertex paths:
```
32—11—1—29—34
8—13—27—17—31
```
Each path uniquely has a size-two vertex cover at positions 2 and 4. Hence the unique clean bank is {11,13,17,29}, and protecting against one lost distinct phase forces all ten vertices. B also has two five-vertex paths, obtained by using its listed pairs; it has the same clean bank and ten-phase budget. No bank protects against two lost phases since each tape permits just two.

In A, an authenticated phase leaves four different-apex ambiguities: 1 distinguishes masks 1/5 via last slot, 11 masks 0/1 via first slot, 13 masks 2/3 via first slot, and 27 masks 2/6 via last slot. The other double fibres have equal apices. Thus one adaptive exact slot read or two fixed slot reads are both necessary and sufficient. With authenticated top parity, the last-slot ambiguities are already separated, so a single fixed read of the first slot suffices and is necessary. In B all apices are 1 or 3, exactly by the first choice, so one fixed first-slot read resolves every phase. The same graph-scale cost does not determine the integer-difference ambiguity.

## Sharp span in the stated ordered CRT class

Require even offsets, anchor 0 fixed, exactly three fixed positions with residue 0 mod 5 and distinct residues mod 7, three ordered disjoint two-choice slots implementing a 4-vertex path with opposite end edges flipped, and all eight tapes locally admissible. Below span 70 each admissible pair of residues (mod 5,7) has exactly one positive even address in [2,70]. The complete finite search chooses two fixed multiples of 10; enumerates 4! bijections between nonzero mod-5 labels and the complementary four mod-7 labels; tests the three possible perfect matchings of the four named labels; and tests the four common bridges joining the matched edges. Reject addresses beyond H, overlapping intervals, or a tape filling mod 3. At H=50 no candidate; at H=52 precisely the two shown. This proves sharp span because any smaller even span is at most 50. Not a global minimum claim for other prime charts, other slot counts, or alternative encodings.

```js
function* perms(a){if(!a.length){yield [];return}
 for(let i=0;i<a.length;i++)for(let p of perms(a.filter((_,j)=>j!==i)))yield[a[i],...p]}
function scan(H){let S=new Set;
 for(let a=10;a<=H;a+=10)for(let b=a+10;b<=H;b+=10){
 let qloop=new Set([0,a%7,b%7]);if(qloop.size!==3)continue;
 let q=[0,1,2,3,4,5,6].filter(x=>!qloop.has(x));
 for(let P of perms(q)){let m=[null,...P];
 function crt(x,y){for(let z=2;z<=H;z+=2)if(z%5===x&&z%7===y)return z;return null;}
 for(let F of [[[1,2],[3,4]],[[1,3],[2,4]],[[1,4],[2,3]]])for(let u of F[0])for(let v of F[1]){
  let t=F.map(([x,y])=>[crt(x,m[y]),crt(y,m[x])]);t.push([crt(u,m[u]),crt(v,m[v])]);
  if(t.flat().some(x=>x===null))continue;
  let slots=[[0],[a],[b],...t.map(x=>x.sort((x,y)=>x-y))].sort((x,y)=>x[0]-y[0]);
  if(slots.some((x,i)=>i&&x[0]<=slots[i-1].at(-1)))continue;
  let good=true;for(let k=0;k<8;k++){let j=0,off=slots.map(x=>x.length===1?x[0]:x[k>>j++&1]);if(new Set(off.map(x=>x%3)).size===3){good=false;break;}}
  if(good)S.add(slots.map(x=>x.join("/")).join(","));
 }}}return [...S].sort();
}
if(scan(50).length||scan(52).join(";")!=="0,6/18,22/24,30,40,46/52;0,6/18,22/24,30,40,48/52")throw Error("span");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const witnessesA=[[[11,3841261],[32,151477]],[[1,2629621],[11,205111]],[[13,36973],[27,1185337]],[[8,655243],[13,1063873]],[[17,44887],[31,1170781]],[[1,3195571],[29,577879]],[[17,51607],[27,1213057]],[[29,2939119],[34,1298989]]];
const witnessesB=[[[11,6610111],[31,4215781]],[[4,489409],[11,281971]],[[3,745993],[13,503383]],[[13,146173],[34,127819]],[[17,44887],[31,1170781]],[[1,3195571],[29,577879]],[[17,51607],[27,1213057]],[[29,2939119],[34,1298989]]];
for(let [last,data,apices] of [[[46,52],witnessesA,[0,4,0,2,1,3,1,3]],[[48,52],witnessesB,[1,3,1,3,1,3,1,3]]]){
 let bank=new Set,edges=[];
 for(let k=0;k<8;k++){
  let a=[0,[6,18][k&1],[22,24][k>>1&1],30,40,last[k>>2&1]];
  let safe=Array.from({length:35},(_,r)=>r).filter(r=>a.every(x=>(x+r)%5&&(x+r)%7));
  if(safe.join()!==data[k].map(x=>x[0]).join())throw Error("phase");
  edges.push(safe);for(let r of safe)bank.add(r);
  let g=a.slice(1).map((x,i)=>(x-a[i])/2);while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
  if(g[0]!==apices[k])throw Error("apex");
  for(let [r,s] of data[k]){let p=[];for(let x=s;x<=s+a.at(-1);x++)if(prime(x))p.push(x-s);if(p.join()!==a.join()||s%35!==r)throw Error("adjacency");}
 }
 let P=[...bank],best=Infinity,opts=[];
 for(let s=0;s<1<<P.length;s++){let b=P.filter((_,i)=>s>>i&1);if(b.length>best||!edges.every(e=>e.some(x=>b.includes(x))))continue;if(b.length<best){best=b.length;opts=[];}opts.push(b.sort((a,b)=>a-b).join());}
 if(P.length!==10||best!==4||opts.join()!=="11,13,17,29")throw Error("bank");
}
```

## Three archive connections

- [S197 minimum-cover polynomial](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/MINIMUM_COVER_POLYNOMIAL.md) retains the matching-cover saturation before factoring path contributions; here the actual two disjoint five-vertex paths force equality and the same unique clean bank, not merely the marginal counts.
- [Quartic Krawtchouk dyadic fold](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/krawtchouk-quartic-dyadic-fold-one-bit-unfolding.md) separates fixed parity from a named bit required to unfold the fibre. Here parity resolves precisely the two last-slot apex ambiguities in A, but not the two first-slot ones.
- [October native Collatz interval matching](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/collatz_interval_matching_20261016d.md) certifies original physical intervals before matching; here slot intervals must be disjoint before prime phase data can be interpreted as independent toggles.

The larger six-vertex cross-component optimum is not realized by these four-vertex paths. The interior windows do not control the leading Gilbreath wall or arbitrary depth. The advantage is a sharp unconditional adjacency fixture rather than assuming realizability of an abstract orientation.
