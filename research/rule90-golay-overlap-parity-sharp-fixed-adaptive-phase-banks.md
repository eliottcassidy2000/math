# The 23-phase Golay relative clock: eleven fixed overlaps, five adaptive if the orbit is known

For the [unnamed binary autocorrelation](https://github.com/eliottcassidy2000/math/blob/cd556f9c2dbfefb3c3477b119f13e0ade3841c25/research/rule90-carousel-arc-noise-and-golay-unnamed-autocorrelation.md) of an even 23-site tape, keep the overlap parities at lags 1,...,11, since lag −i repeats lag i and lag zero is zero. Off the two axes their 89-step Rule 90 phases are identified with the 23 elements of a coset of H=<zeta> in F_2048^×, with zeta a primitive 23rd root. The field multiplier for the clock generates H. There are 89 possible cosets.

**Exact query law.**
- A universal fixed bank must keep **all eleven** overlaps. This is true even for the fixed bank on one particular known coset, H itself.
- With the coset known, **five adaptive overlap queries** always suffice and are optimal, on each of the 89 cosets.
- The minimum fixed counts over the 89 individual cosets are 5 on 22 cosets, 6 on 55, 7 on 11, and 11 on one. The difference between a known-orbit adaptive read and a universal fixed read is therefore genuine.

## Algebraic lower bound and a fault distinction

The eleven field elements zeta^i+zeta^(−i), i=1,...,11 form a binary basis. If a symmetric tape polynomial with constant coefficient zero vanished at zeta, it would also vanish at zeta^−1 by symmetry, and at 1 since its paired terms cancel at 1. These are the three CRT factors, so the polynomial is zero. In particular the unit-coordinate difference at lag i is exactly the field difference between zeta^i and zeta^−i, both of which lie in H. Any omitted coordinate creates a pair of same-orbit phases that collide. More generally a fixed bank of arbitrary **linear parity pools**, if it has a nonzero kernel element v, also fails: for any h≠1 in H, take w=v/(1−h), then w and hw are in one mixed orbit and differ by v. Thus rank eleven is necessary.

The same argument gives exact universal fault budgets with arbitrary linear pools: the minimum distance must be at least 2t+s+1 for t substitutions and s erased reports, because every nonzero difference is represented within one coset. In particular one erasure needs twelve linear reads (add overall parity), and one wrong read needs fifteen: the [15,11,3] binary Hamming code meets the bound, and a radius-one ball bound rules out fourteen. These pooled reads are not the same as distinct raw overlap locations; the eleven independent raw coordinates themselves have universal distance one.

## Replay of all known-coset banks

The finite-field polynomial and the mixed-clock identification are from [the exact Golay computation](https://github.com/eliottcassidy2000/math/blob/04b2e85850c167fb0d19543398f45e440e0cad84/research/heraclitus_first_42_rule90_golay_centroid_clock.md). For a candidate coset, recursively split its remaining 23 candidates by one of eleven lag bits, minimizing one plus the worse child depth. Already read bits cannot split either child again, so there is no physical reread. The information lower bound is ceil(log2 23)=5.

```js
const g=2787;
function mul(a,b){let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&2048)a^=g;}return z;}
const P=[1];for(let i=1;i<23;i++)P.push(mul(P[i-1],2));
if(mul(P[22],2)!==1||new Set(P).size!==23)throw Error("clock");
const v=P.slice(1,12).map((a,i)=>a^P[22-i]),inv=new Int32Array(2048).fill(-1);
for(let m=0;m<2048;m++){let w=0;for(let i=0;i<11;i++)if(m>>i&1)w^=v[i];
 if(inv[w]!==-1)throw Error("basis");inv[w]=m;}
const seen=new Set(), fixed={}, adaptive={};
function pop(z){let n=0;while(z){z&=z-1;n++;}return n;}
const pool=Array.from({length:2048},(_,i)=>i).sort((a,b)=>pop(a)-pop(b));
for(let i=1;i<2048;i++)if(!seen.has(i)){
 let w=i,S=[];
 do{S.push(inv[w]);seen.add(w);w=mul(w,2);}while(w!==i);
 if(S.length!==23)throw Error("orbit");
 const l=pop(pool.find(m=>new Set(S.map(x=>x&m)).size===23));
 fixed[l]=(fixed[l]??0)+1;
 const A=Array.from({length:11},(_,d)=>S.reduce((m,a,j)=>m|((a>>d&1)<<j),0));
 const memo=new Map();
 function depth(m){
  if(!(m&(m-1)))return 0;if(memo.has(m))return memo.get(m);
  let ans=99;for(const a of A){const b=m&a,c=m&~a;if(b&&c)ans=Math.min(ans,1+Math.max(depth(b),depth(c)));}
  memo.set(m,ans);return ans;
 }
 const d=depth((1<<23)-1);adaptive[d]=(adaptive[d]??0)+1;
}
if(JSON.stringify(fixed)!=='{"5":22,"6":55,"7":11,"11":1}'||
 JSON.stringify(adaptive)!=='{"5":89}')throw Error("query census");
```

Known coset is a genuine side condition. This does not identify the original tape inside an autocorrelation fiber, and it makes no claim about adaptive cost if the input orbit is not supplied.
