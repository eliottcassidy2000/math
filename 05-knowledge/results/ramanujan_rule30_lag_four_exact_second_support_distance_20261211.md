# Lag-four Rule 30 support: the first two distances and all their witnesses

**PROVED for \(d\ge7\)** and every two-bit terminal guard. The distinct Booleanized rows are indexed by the retained right suffix \(b_1,\ldots,b_{d-1}\). The minimum nonzero Hamming distance is \(F_{d-1}\), as in [Heraclitus](heraclitus_rule30_lag_four_support_exact_fibonacci_distance_20261211.md). The next distinct distance is exactly \(F_{d-1}+F_{d-5}\). Neither shell contains a pair that differs beyond \(b_1\).

More precisely, the closest pairs have the same tail with \(b_2=0,\ b_3\) arbitrary, and all \(b_4,\ldots,b_{d-1}=0\); there are exactly two pairs. The second shell has the same conditions except that a single 1 is inserted at \(b_5\) or \(b_{d-2}\). Thus there are two second-shell pairs at \(d=7\) and four at \(d\ge8\). These distances compare entire marked Boolean support profiles, not individual outputs, probabilities, or an unmarked tournament invariant.

## Separate pairs whose last disagreement is not b₁

Use the inherited path language: in a row's frame \(z_t=x_t\oplus b_{t+2}\), edge \((t,t+1)\) forbids 11 exactly when \(b_{t+1}=0\). Write \(s\) for the last differing index in the two right suffixes. The frames agree at every \(t\ge s-1\) and disagree at \(t=s-2\) if that index exists. The edge \((s-1,s)\) is active in exactly one row. Throughout, any unspecified interval can be filled by all independent sets of its *fully constrained* path in the allowed row's frame, even when the actual row has fewer constraints. A path on \(a\) sites has \(F_{a+2}\) such fillings.

Suppose \(2\le s\le d-1\) and the preceding edge \((s-2,s-1)\) is active in at least one row. In a row where it is active, force the two bits there to 11 and the common bit \(z_s\) to 0. The other row has 01 there and allows all path fillings on the exterior intervals. This gives \(F_sF_{d-s+1}\) witnesses. Independently, use the row where \((s-1,s)\) is inactive: force \(z_{s-1}=z_s=1\), \(z_{s-2}=0\), and \(z_{s+1}=0\) when present. This gives \(F_sF_{d-s}\) witnesses, also at \(s=d-1\) where \(F_1=1\) denotes an empty final interval. The witnesses are disjoint by the common bit \(z_s\). For \(s<d-1\) the sum is \(F_sF_{d-s+2}\ge F_d\) by the Fibonacci product identity. For \(s=d-1\) the sum is \(2F_{d-1}\). Both exceed \(F_{d-1}+F_{d-5}\).

Now suppose the preceding edge is inactive in both. The usual witness forces \(z_{s-1}=z_s=1\) and \(z_{s+1}=0\) when present, leaving \(z_{s-2}\) unrestricted. For \(s=d-1\), choose the extra subfamily \(z_{d-3}=1,z_{d-4}=0\) on the outside of the pair, instead of \(z_{d-3}=0\) as in the standard \(F_{d-1}\) bound. This adds \(F_{d-2}\) witnesses, more than needed. For \(2\le s\le d-2\) the usual witness count is \(F_{s+1}F_{d-s}=F_{d-1}+F_{s-1}F_{d-s-2}\). At \(s=2\) the increment is already \(F_{d-4}>F_{d-5}\). At \(3\le s\le d-3\) it is at least \(F_{d-5}\): for positive \(a,b\) with \(a+b=d-3\), \(F_aF_b\ge F_{d-5}\) by the identity for \(a,b\ge2\), and directly if \(a=1\) or \(b=1\).

To make that last comparison strict, and to handle \(s=d-2\) where the usual increment is zero, examine the next earlier edge \((s-3,s-2)\). The bit \(z_{s-3}\) is common because the preceding edge is inactive in both rows, hence \(b_{s-1}=1\) in both. If the next earlier edge is active in some row, force \(z_{s-3}=z_{s-2}=1\) in that row. In the other row the pair is 10; take its neighboring bits \(z_{s-4}=0\) if present and \(z_{s-1}=0\). This supplies additional witnesses distinct from the usual ones by the common bit \(z_{s-1}\). If the edge is inactive in both, force 11 there in the allowed row of the usual witness, with \(z_{s-4}=0\) if present. These are extra witnesses not counted by the full-path filling. In either case at \(s=d-2\), the unrestricted first \(s-4\) sites alone give at least \(F_{s-2}=F_{d-4}\) extra witnesses. Thus every \(s\ge2\) beats the second shell strictly.

## The first edge is a deletion problem on a shorter path

If \(s=1\), both frames agree everywhere. The rows are nested, and their difference consists of words with \(z_0=z_1=1\) satisfying the common remaining constraints. If \(b_2=1\), the independent-set bound on sites \(2,\ldots,d-1\) is \(F_d\), too large. Otherwise \(z_2=0\) is forced and the residual path is on \(n=d-3\) sites \(3,\ldots,d-1\). Its edge constraints are controlled by \(b_4,\ldots,b_{d-1}\), not \(b_3\). Keeping all of them gives \(F_{n+2}=F_{d-1}\).

If just the residual edge \((r,r+1)\), indexed from 0, is deleted, the new independent sets contain both its endpoints. Pin their outside neighbors to zero where present. The increase is \(F_{r+1}F_{n-r-1}\). For \(n\ge4\) this is minimized at \(r=1,n-3\), by the exact identity
\[
 F_aF_b-F_{a+b-2}=F_{a-2}F_{b-2}\quad(a,b\ge2)
\]
and the strictly larger increment when one index is 1. If two or more edges are deleted, keeping everything else empty shows each deleted edge admits its own two-vertex set, so the increase is strictly larger than that from any one deleted edge. This gives both shells and the stated positions in the original right suffix.

## Archive and replay

March's [S67k lattice-gas notes](../../03-artifacts/drafts/fibonacci-ocf-lattice-gas-synthesis.md) use paths as an analogy for forbidden simultaneous odd cycles. Here the path is literal, and its **single-edge deletion cost** governs the second Hamming shell; no identification with ordinary tournament cycle counts is made. Reread the independent-set graph formalism in [Prodinger–Tichy, *Fibonacci numbers of graphs*](https://www.fq.math.ca/Scanned/20-1/prodinger.pdf). The next question is the boundary at which pairs with two genuine right-bit disagreements first compete with the single-edge deletion hierarchy.

The replay independently checks all 204,032 selected row pairs through width 10, including all guards at widths 7 and 8; the proof covers all widths and guards.

```js
const F=[0,1];for(let t=2;t<=15;t++)F[t]=F[t-1]+F[t-2];
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
let checks=0;
for(let d=7;d<=10;d++)for(let g=0;g<(d<=8?4:1);g++){
 const n=1<<d,V=n/2,rows=[];
 for(let j=0;j<V;j++){
  const shift=(2*j+g*n)>>2, mask=(V-1)^j;
  let row=0n;
  for(let x=0;x<n;x++){const z=x^shift;if(!(z&(z>>1)&mask))row|=1n<<BigInt(x);}
  rows.push(row);
 }
 const low=new Set([0,4]),high=new Set;
 for(const r of [5,d-2])for(const b of [0,4])high.add((1<<(r-1))|b);
 for(let i=0;i<V;i++)for(let j=0;j<i;j++){
  const got=pop(rows[i]^rows[j]),base=F[d-1],next=base+F[d-5];
  const close=i===j+1&&low.has(j),runner=i===j+1&&high.has(j);
  if((got===base)!==close||(got===next)!==runner||got<base||(!close&&got<next))
    throw Error(JSON.stringify({d,g,i,j,got,base,next}));
  checks++;
 }
}
console.log(checks);
```

## Follow-up: exact minimum for every last differing bit

For each \(2\le s\le d-1\), among pairs whose last differing right bit is \(b_s\), the exact minimum distance is
\[
 2F_sF_{d-s}.
\]
In particular the smallest distance for a difference anywhere beyond \(b_1\) is \(2F_{d-2}\) for \(d\ge5\). At \(d\ge7\) this is \(F_{d-6}\) above the second shell, so the earlier strict gap has an exact size.

If the preceding edge is active in either row, the two witness classes already give \(F_s(F_{d-s}+F_{d-s+1})\ge 2F_sF_{d-s}\). Otherwise both rows factor across that inactive edge into a prefix on sites \(0,\ldots,s-2\) and a suffix beginning at \(s-1\). Let their prefix supports be \(A,A'\) and suffix supports \(C,C'\), where \(C'\subseteq C\) because the suffix frames coincide and only their first edge differs. Then the distance is exactly
\[
 |A|(|C|-|C'|)+|A\triangle A'|\,|C'|.
\]
The suffix bounds are \(|C|-|C'|\ge F_{d-s}\) and \(|C'|\ge F_{d-s+3}\) (the smaller suffix has length \(d-s+1\)). If \(s=2\) the prefix is one free bit. If \(s\ge3\) and the last edge of the prefix is inactive in both rows, that final prefix bit is free, so \(|A|\ge2F_s\) by filling the first \(s-2\) sites. In the remaining case \(|A|\ge F_{s+1}\), while the earlier-edge 11/10 witness, now within the prefix, proves \(|A\triangle A'|\ge F_{s-2}\). The formula exceeds \(2F_sF_{d-s}\) since \(2F_s-F_{s+1}=F_{s-2}\) and \(F_{d-s+3}>F_{d-s}\).

For equality, set the common \(b_{s-2},b_{s-1}\) to 1 when \(s\ge3\) (only \(b_1=1\) when \(s=2\)), and every other common unguarded bit to 0. Toggle \(b_s\). The prefix supports coincide: the only changed anchor there belongs to the isolated final prefix site. The common prefix support has exactly \(2F_s\) outputs, and the suffix deletion adds exactly \(F_{d-s}\). Minimizing the formula over \(s\ge2\) gives the claimed \(2F_{d-2}\) by the Fibonacci identity, with equality at \(s=2\) or \(d-2\).

The same enumeration verifies the exact minimum conditional on each \(s\):

```js
const F=[0,1];for(let t=2;t<=15;t++)F[t]=F[t-1]+F[t-2];
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
let checks=0;
for(let d=7;d<=10;d++)for(let g=0;g<(d<=8?4:1);g++){
 const n=1<<d,V=n/2,rows=[];
 for(let j=0;j<V;j++){
  const shift=(2*j+g*n)>>2, mask=(V-1)^j;
  let row=0n;
  for(let x=0;x<n;x++){const z=x^shift;if(!(z&(z>>1)&mask))row|=1n<<BigInt(x);}
  rows.push(row);
 }
 const by=Array(d).fill(Infinity), low=new Set([0,4]),high=new Set;
 for(const r of [5,d-2])for(const b of [0,4])high.add((1<<(r-1))|b);
 for(let i=0;i<V;i++)for(let j=0;j<i;j++){
  const got=pop(rows[i]^rows[j]),base=F[d-1],next=base+F[d-5];
  const close=i===j+1&&low.has(j),runner=i===j+1&&high.has(j);
  if((got===base)!==close||(got===next)!==runner||got<base||(!close&&got<next))
    throw Error(JSON.stringify({d,g,i,j,got,base,next}));
  const s=32-Math.clz32(i^j);by[s]=Math.min(by[s],got); checks++;
 }
 for(let s=2;s<d;s++)if(by[s]!==2*F[s]*F[d-s])throw Error(JSON.stringify({d,g,s,got:by[s]}));
}
console.log(checks);
```
