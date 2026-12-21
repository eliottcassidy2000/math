# A six-cell collar makes every Prouhet rung differ through its apex

[Gauss's odd glue](https://github.com/eliottcassidy2000/math/blob/6c7d383892e00257b2994249be9f0dcf268beba5/research/gauss-gilbreath-odd-glue-prouhet-apex-survival.md) produces a 63-step clock: the uncollared tapes can agree in their last one or five rows, depending on r mod 3. Append the **same six entries (4,2,2,0,0,2)** to each raw level tape. Now for every r≥0 the pair differs in **every literal binary row from depth three through the final cell**, while all mixed moments through degree r+2 and all three shadows still agree.

Six is the shortest *uniform common appended collar* for this fixed block family. The sharp lengths by r mod 3 are 0, 5, and 3, respectively. Collars can depend on the residue class if uniform length is not required.

A second improvement is local arithmetic: the collared pair requires only the common odd dilation **3**, rather than a dilation by the entire small-prime product. This is optimal for wheel admissibility throughout the family. The drift then bears the small-prime burden described below. Actual prime realization remains conditional on Dickson; no claim about the prime-2 wall follows.

## Why the collar works

Use Gauss's A=(0,2,2,4,3), B=(0,2,3,2,4) and intervening G=(4,2,2,0). The collar is a prefix of G followed by A. Thus the original literal seam check guarantees both collared third rows remain binary. All subsequent rows are binary, and the common cells cancel in the board difference polynomial, so the same moment order applies.

Let N=9·2^r−4 be the uncollared length. The raw parity difference is the restriction of the period-nine word c=001010000. Its first nonzero position after the last site is **N+6** (zero-based). Hence appending up to six common cells still leaves exactly the corresponding restriction of c, even though the parity differences on those new cells are all zero. The cyclic image of c under repeated 1+S has period 63 and never vanishes. Thus every row of width at least nine differs automatically. For width w≤8 the test is whether the first w positions of the clock at depth N+s−w vanish, where s is the collar length. The relevant N residues mod 63 are 5,14,32. The agreeing widths are:

| s | r mod 3 = 0 | r mod 3 = 1 | r mod 3 = 2 |
|---:|---|---|---|
| 0 | none | 1 | 1–5 |
| 1 | none | 1–2 | 1–6 |
| 2 | 1 | 1–3 | 1–7 |
| 3 | 1–2 | 1–4 | none |
| 4 | 1–3 | 1–5 | none |
| 5 | 1–4 | none | none |
| 6 | none | none | none |

As always ignore widths beyond the depth-three row in the shortest examples. The terminal cell alone is already enough for the lower bound on a uniform collar: at each s<6 it agrees for at least one residue class. No different choice of identical appended entries can change that parity-versus-depth test as long as we ask for a binary terminal difference.

## Local prime admissibility at dilation three

Choose increasing half-offsets C(Mi+a_i), with C positive odd. For the first tape the initial nine-site prefix A,G occurs at every rung, including r=0 under this six-cell collar. Modulo 3, the sets of residues of Mi+a_i on that prefix are all of Z/3 for each M mod 3. Hence 3 must divide C; without it one retained prime is divisible by 3. Conversely take C=3 and choose M divisible by every prime p≥5 through the collared length, with M≥5. The a_i use only {0,2,3,4}; those four residues do not fill any such prime wheel. At p=3 the dilation gives a single residue; larger primes cannot be filled by the number of forms. Thus C=3 is sufficient **as an admissibility statement**. Distinct large guard primes can force the omitted odd candidates composite, as in [Littlewood's construction](https://github.com/eliottcassidy2000/math/blob/161d53df47679b0ba0f8c163232a6901e46862ea/research/littlewood-gilbreath-prouhet-tensor-trades-and-moment-decoder.md). Simultaneous primality of the retained sites is still conditional.

The drift is genuinely constrained: block starts at indices 9j for j=0,…,2^r all have level 0; the last is the first cell of the appended A prefix. For any odd prime p≤2^r+1, p≠3, these sites exhaust the wheel unless p divides C·M. This is a lower bound on the combined dilation and drift for this construction. It does not rule out smaller-scale *different* constructions.

## Replay

```js
const A=[0,2,2,4,3],B=[0,2,3,2,4],G=[4,2,2,0],U=[...G,0,2],c=[0,0,1,0,1,0,0,0,0];
const step=x=>x.map((b,i)=>b^x[(i+1)%x.length]);
let x=c,orbit=[];do{orbit.push(x);x=step(x)}while(x.join("")!==c.join(""));
if(orbit.length!==63||orbit.some(v=>!v.some(Boolean)))throw Error("clock");
const clean=(n,s)=>Array.from({length:8},(_,i)=>i+1).every(w=>orbit[(n+s-w+63)%63].slice(0,w).some(Boolean));
const ms=[5,14,32].map(n=>Array.from({length:7},(_,s)=>s).find(s=>clean(n,s)));
if(ms.join()!=="0,5,3"||![5,14,32].every(n=>clean(n,6)))throw Error("collar");
function tape(r,flip){const out=[];for(let i=0;i<2**r;i++){
 let b=flip;for(let j=i;j;j&=j-1)b^=1;
 if(i)out.push(...G);out.push(...(b?B:A))
}return out.concat(U).map((a,i)=>6*i+a)}
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]))}
let checked=0;for(let r=0;r<=7;r++){let a=tape(r,0),b=tape(r,1);
 for(let depth=1;a.length>1;depth++){a=fold(a);b=fold(b);if(depth>=3){
 if(a.some(x=>x>1)||b.some(x=>x>1)||a.every((x,i)=>x===b[i]))throw Error([r,depth]);checked+=a.length;
 }}
}
console.log({clock:orbit.length,ms,checked});
```
