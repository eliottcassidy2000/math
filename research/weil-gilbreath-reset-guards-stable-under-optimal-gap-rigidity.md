# Reset guards survive changes of physical tape at optimal density

[Heraclitus's named-tape audit](https://github.com/eliottcassidy2000/math/blob/82caef53152449b59a980bb22395b2b40fe455cd/research/heraclitus-gilbreath-periodic-universal-synchronized-reset-guards.md) found that 283 and 389 individually force every synchronized seam on four particular tapes. Now combine the [gap-pattern rigidity](https://github.com/eliottcassidy2000/math/blob/4ca42add4d7eb1ae14452aa1251a8b587ef07363/research/hardy-gilbreath-hub-optimal-packing-gap-rigidity.md) with shared-block tests on linear tapes, without imposing periodic physical words.

- **Depth 8:** both 283 and 389 force every seam of any tape whose passing-start gaps repeat 224233. The tape itself need not be periodic.
- **Depth 9:** 389 forces every seam between overlapping passing windows. Its capacity is ten and the least gap is two. In contrast, **283 need not reset at any of the three gap-two seams in the pairwise test**, on the same alternative density-optimal tape.
- **Depth 10:** 389 forces every gap-six seam by capacity, without periodicity.

Thus the synchronized reset rates at every periodic density optimizer at depths eight and nine are 3/8 and 5/14 per physical return. All claims are modular, not bounds for actual prime runs.

## Depth eight: contextual exclusions and stability

For each cyclic seam in 224233 require the full local depth-eight bank on its two windows and their neighboring windows, with every prime phase allowed to reselect independently. Require one extra shared absolute phase between the central pair at the named prime. A phase provides one Cartesian box of permissible physical block choices. The shifted boxes must agree on each common block; there is no wrap on the finite test tape. All such systems fail with the following respective sufficient radii, measured in gaps on *each* side of the central seam:
```
283: 3,2,3,3,2,2
389: 1,2,0,2,0,0
```
These are sufficient contexts, not minimum prime cores. On a finite stretch with n gaps and E edges off Hardy's rigid cycle, at least n−5E−4 seams force 389 and at least n−7E−6 force 283. Indeed each off-cycle edge spoils at most five or seven centered contexts, plus the boundary allowances. Hardy's bound E≤11Δ+10 gives explicit stability as depth-eight density approaches 3/8.

## Depth nine: pairwise zeros do not give a zero-reset schedule

At 283 the capacity is 12. With gap word 22325, the gap-three and gap-five seams force a reset. The windows starting 0,2,4 span 13 returns, so at least one of their two intervening seams must reset in any schedule. This requires **three resets per 14 returns**. The period-fourteen tape
```
5,102,41,30,3,63,89,5,102,41,102,15,69,14
```
passes at starts 0,2,4,7,9. Each of the three gap-two seams individually permits one absolute 283 phase on both incident windows. To attain three actual changes, group (0,2), the singleton 4, and (7,9), and repeat the partition. The obstruction to simultaneous reuse is present even though each pair can reuse locally.

This connects the [physical three-window overlap test](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md), the [local seam budget](https://github.com/eliottcassidy2000/math/blob/d101338bcaa4c4e3e8c99b69c82172abff35ebb7/research/riemann-gilbreath-short-overlap-phase-resets-and-periodic-witness-cost.md), and the [finite-prefix phase-reset law](https://github.com/eliottcassidy2000/math/blob/3c27575468210a65204900ef872cbae1cb1f4fbb/research/weil-gilbreath-finite-prefix-reset-second-term.md): a boundary can be legal in isolation and still have to reset in an optimal chain.

## Integer replay

Generate `blocks` via the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), and load `prepare,witness` from the [full-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). The extra bank is constructed directly so an absent phase cannot be confused with a universal box. A search cap does not pass the exclusion assertion.

```js

function phaseBoxes(m,p){
 const D=blocks.filter(b=>b.length>1), B=blocks.filter(b=>b.length===1).flat(2), full=D.reduce((v,b,i)=>v|(BigInt((1<<b.length)-1)<<BigInt(3*i)),0n);
 let F=new Array(p).fill(full);
 for(const o of B)F[(p-o%p)%p]=0n;
 D.forEach((b,i)=>b.forEach((C,j)=>{const t=~(1n<<BigInt(3*i+j));for(const o of C)F[(p-o%p)%p]&=t;}));
 F=F.map(f=>D.every((_,i)=>((f>>BigInt(3*i))&7n))?f:0n);
 const H=new Set;
 for(let r=0;r<p;r++){
  let v=0n;for(let j=0;j<m;j++){const f=F[(r+60060*j)%p];if(!f){v=0n;break;}v|=f<<BigInt(15*j);}
  if(v)H.add(v);
 }
 return [...H];
}
function world(m,Q,S){
 const B=prepare(blocks,m), whole=Array.from({length:Q},(_,i)=>(B.whole&32767n)<<BigInt(15*i)).reduce((a,b)=>a|b);
 const A=Array.from({length:5*Q},(_,i)=>1n<<BigInt(3*i)).reduce((x,y)=>x|y);
 const nz=x=>((x|(x>>1n)|(x>>2n))&A)===A;
 function shift(v,s,L){
  let x=whole;
  for(let j=0;j<L;j++){
   const k=BigInt(15*((s+j)%Q));
   x&=((v>>BigInt(15*j)&32767n)<<k)|~(32767n<<k);
  }return x;
 }
 const fold=(H,s,L)=>[...new Set(H.map(v=>shift(v,s,L)).filter(nz))];
 const banks=S.flatMap(s=>B.banks.map(([p,H])=>[p+s/100,fold(H,s,m)]));
 function test(i,ps) {const s=S[i], gap=(S[i+1]??Q+S[0])-s;
 const aug=ps.map(p=>[p+.99,fold(phaseBoxes(m+gap,p),s,m+gap)]);
 const [z,c]=witness({whole,nz,banks:banks.concat(aug)},100000);
 return [z,c];
 }return test;
}

const G=[2,2,4,2,3,3], radii=[[3,2,3,3,2,2],[1,2,0,2,0,0]];
for(let t=0;t<2;t++)for(let i=0;i<6;i++){
 const r=radii[t][i],p=[283,389][t],S=[0];
 for(let j=-r;j<=r;j++)S.push(S.at(-1)+G[(i+j+6)%6]);
 const [z]=world(8,S.at(-1)+8,S)(r,[p]);if(z!=="0")throw Error("not forced");
}
for(const [p,c] of [[283,12],[389,10]])if(!phaseBoxes(c,p).length||phaseBoxes(c+1,p).length)throw Error("capacity");
let wordsRaw=[[]];for(const B of blocks)wordsRaw=wordsRaw.flatMap(x=>B.map(y=>x.concat(y)));
const V=[5,102,41,30,3,63,89,5,102,41,102,15,69,14];
function countRes(start,len,p){
 const s=new Set;for(let j=0;j<len;j++)for(const o of wordsRaw[V[(start+j)%14]])s.add((o+j*60060)%p);
 return s.size;
}
for(const s of [0,2,4,7,9]){
 for(const [p] of prepare(blocks,9).banks)if(countRes(s,9,p)===p)throw Error("local");
 for(const p of [283,389])if(countRes(s,9,p)===p)throw Error("marked local");
}
for(const s of [0,2,7])if(countRes(s,11,283)===283)throw Error("seam");

```
