# Exact local radius for up to ten probes in every Gilbreath midpoint window

The [sharp radius-two result](https://github.com/eliottcassidy2000/abstract-structures/blob/8eee01553d0e961b4de7f833ba5da221520dd834/abstract-concepts/gilbreath-true-midpoint-probes-sharp-two-unit-repair.md) puts one independently prescribable probe near every midpoint. What if we want r explicitly **distinct** candidates in every window? The two locally prime-admissible phases of the cap-18 reflected 00100 lift give the same exact local radii, for tail length at least 130:

| probes per gap r | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| least local radius | 2 | 6 | 8 | 10 | 13 | 16 | 18 | 22 | 24 | 26 |

Here local means every proposed prime, including all marks and all chosen probes, simultaneously avoids a divisor at each prime. The table does **not** claim unconditional prime occurrence for r>=2: probes within a given window have parallel linear parts, so the finite-complexity theorem used for one probe does not apply.

## Compress the long packet to twelve windows

The marks have form x+2jA+C_j and the true midpoint has form x+(2j+1)A+M_j. The entire offset set B is described in the [two-phase terminal note](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md). For phase 0 the flat midpoint offsets are 0,34,70. For phase 4 they are 4,34,70,174. Add the nonflat midpoint offsets and deduplicate; each phase has exactly twelve types. Selecting the same relative offset list whenever a window type repeats is permitted since different gaps contain different integers for A large.

For any odd p no larger than the length of the flat run, the marks force A=0 mod p. Thus for the finite decision problem through Pmax=|B|+12r (at most 130 in the table), every odd p imposes the **same** omitted offset class throughout the packet. One can pick any one residue not occupied by B, then delete it from all twelve windows. At p=2 all probe offsets must share one parity, namely A mod 2, since x is odd. A branch that leaves fewer than r options in one window can be discarded. This necessity does not assume probes at repeated windows are chosen identically: the same omitted residues filter every copy.

Conversely any surviving branch yields a fixed list of r offsets per type. Its union with B has at most Pmax elements, hence is automatically admissible at larger primes if A=0 there. To realize all the local tests for the *finite packet* at once, choose A divisible by the odd primes through the total number of marked and proposed forms, with the chosen parity and large enough that all probes are in their gaps. Beyond that total, the forms cannot cover a prime residue field even if A is nonzero. The omission choices for x can be combined by CRT.

If Dickson's conjecture is assumed, every prime/composite labeling of the selected probes is attainable in the resulting finite packet with fixed A. Force each requested composite offset on a different auxiliary prime larger than the packet span, impose the constraints by CRT, and apply Dickson to the remaining affine forms in x. Distinct positions make every forced composite constraint harmless to the marked primes. Without Dickson, the one-probe result retains its previous unconditional finite-complexity proof; for several probes in the same window the local wheel result is the conclusion.

## Exact search and all lower bounds

The same search tests one below each claimed radius, proving minimality, and checks the returned offsets at every prime up to Pmax. It works for any fixed r whenever the flat run is at least Pmax.
```js

const ptest=p=>p>=2&&Array.from({length:p-2},(_,i)=>i+2).every(q=>q*q>p||p%q);
const mod=(x,p)=>(x%p+p)%p;
const Bs=[[0,4,18,34,70,102,130,150,174,190],[0,4,18,34,70,102,130,150,174]];
const Ms=Bs.map((B,i)=>[...new Set([i?4:0,34,70,...B.slice(1).map((c,i)=>(c+B[i])/2),...(i?[174]:[])])].sort((a,b)=>a-b));
function test(B,M,r,R){
 const bound=B.length+M.length*r;
 let ps=Array.from({length:bound-2},(_,i)=>i+3).filter(ptest);
 let skipped=0;
 for(let parity=0;parity<2;parity++){
 const cand=M.map(v=>Array.from({length:2*R+1},(_,j)=>v-R+j).filter(x=>mod(x,2)===parity));
 if(cand.some(x=>x.length<r))continue;
 function go(k,C,h){
  if(k===ps.length)return {parity,choices:C.map(c=>c.slice(0,r)),h,bound};
  const p=ps[k], opt=Array.from({length:p},(_,i)=>i).filter(x=>B.every(b=>mod(b,p)!==x));
  if(opt.length>1&&C.every(c=>c.length>=r&&c.every(v=>opt.every(x=>mod(v,p)!==x))))return go(k+1,C,[...h,[p,opt[0]]]);
  for(const x of opt){
   const A=C.map(c=>c.filter(v=>mod(v,p)!==x));
   if(A.some(c=>c.length<r)){skipped++;continue}
   const q=go(k+1,A,[...h,[p,x]]);if(q)return q;
  }
  return null;
 }
 const q=go(0,cand,[]);if(q)return {...q,skipped};
 }return null;
}

const W=[2,6,8,10,13,16,18,22,24,26];
for(let i=0;i<2;i++)for(let r=1;r<=W.length;r++){
 const R=W[r-1],a=test(Bs[i],Ms[i],r,R);
 if(!a||test(Bs[i],Ms[i],r,R-1))throw Error("radius");
 const F=[...Bs[i],...a.choices.flat()];
 for(let p=3;p<=a.bound;p++)if(ptest(p)&&new Set(F.map(x=>mod(x,p))).size===p)throw Error("wheel");
 for(let j=0;j<Ms[i].length;j++)if(new Set(a.choices[j]).size!==r||
   a.choices[j].some(x=>Math.abs(x-Ms[i][j])>R||mod(x,2)!==a.parity))throw Error("probe");
}
```
