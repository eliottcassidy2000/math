# Mixed-depth cold clips leave a free seam with an exact retirement clock

**Scope:** a common finite row with alphabet {0,2}, no distribution or cap claim for real prime gaps. Divide by two and let D denote the binary adjacent XOR difference. The [same-depth overlap](https://github.com/eliottcassidy2000/math/blob/f78ccae7a76cdbfff740093c90cd97fefff1e69b/research/erdos-gilbreath-untouched-prime-cooling-alias-and-overlap-rank.md) and the [dyadic endpoint graph](https://github.com/eliottcassidy2000/math/blob/b6348cefbc8375021195d55230a4c7850f8b5b40/research/littlewood-gilbreath-overlapping-dyadic-cold-certificates.md) are two interfaces for low information. Here the reports can be at *arbitrary different* depths, not necessarily powers of two.

Take a row of length n with two clips [0,L) and [R,n), where R≤L. Each clipped report includes its entire row, zero on the left at depth a and on the right at depth b. Reflect the line if needed so that a≤b, and require both reported rows nonempty. Put N=n−b and A=max(0,L−b).

**Exact live seam.** The set of possible merged rows at depth b consists of precisely the vectors supported on [A,R), interpreted as empty if A≥R. In particular the exact completion budget at that depth is max(0,R−A) named binary reads. This many independent fair bits are left under a uniform seed conditioned on the two reports. If both clips reach b, this is max(0,b−overlap); if the left clip is shorter, the budget is R, not b−overlap.

Proof. At depth a the full row ranges freely by surjectivity of D^a; the left report just fixes its first L−a entries to zero. Advance another b−a rows. Exactly max(0,(L−a)−(b−a)) initial output coordinates are forced by that prefix: any remaining coordinates are filled from left to right using the unit rightmost coefficient of D^(b−a). The right report then sets output starts R and higher to zero. This proves surjectivity onto the free seam; constant-sized fibers follow by linearity. For exact certification, leaving any one free site unread permits a single pulse there on the all-zero transcript.

## Exact delay until the two reports force cooling without another read

For a depth-b site k, let u=k and v=N−1−k. Write M(k) for its last nonzero time as a single pulse, measured from b. Lucas's stencil gives
```
M(k) = max {i+j : 0 <= i <= u, 0 <= j <= v, i & j = 0}.
```
A nonzero coefficient is precisely a left/right choice with no common binary digit, and each pulse has at most one contribution per output. This is the carry-free mechanism from the [older cap-three erase-time archive](https://github.com/eliottcassidy2000/math/blob/ca0445b292372efd35992a9baee402487df36fce/05-knowledge/results/gauss_gilbreath_cap_three_erase_times_carry_free_20261212.md), used here for arbitrary pulse positions.

If u&v=0, then M=u+v. Otherwise let Q be twice the highest power of two in u&v. The closed form is
```
M = Q * floor((u|v)/Q) + Q - 1.
```
Above the highest shared bit, take both original prefixes, which are disjoint there. Keep the shared bit on one operand and drop it on the other; the latter is now strictly under its bound and can fill every remaining lower bit not used by the first. This attains the formula. Any pair that deviates from one of the prefixes earlier loses a higher bit, which cannot be recovered by the lower bits; otherwise the prefix is fixed and its lower suffix is at most Q−1.

If the seam is empty, the guaranteed extra cooling depth is zero. Otherwise it is **one plus the largest M(k) over seam sites**. All pulse basis vectors are zero at that time, and one attains the preceding time, proving sharpness. If this answer is N, no nonempty row is forced cold before the triangle runs out. At an earlier time s, the exact extra-read budget is the rank of the depth-s Pascal matrix restricted to the seam columns: a row basis is sufficient, and fewer binary reads cannot exclude every nonzero target vector on the all-zero branch.

Example: n=11, L=7, R=4, a=2, b=4. The seam at depth 4 is the one site k=3 in a length-seven row. It can be hot for three more steps, but is forced cold at total depth 8 while three output sites still exist. Its pure pulse goes through 0001000 → 001100 → 01010 → 1111 → 000. This is a certified retirement caused by the finite geometry, not evidence that the missing bit had originally been zero.

## Replay: 1,549 mixed-depth layouts and 2,485 single pulses

```js
function D(a,t){while(t--)a=a.slice(1).map((v,i)=>v^a[i]);return a;}
function last(A,B){const C=A&B;if(!C)return A+B;const q=2**(1+Math.floor(Math.log2(C)));return Math.floor((A|B)/q)*q+q-1;}
let clips=0,pulses=0;
for(let n=2;n<=8;n++)for(let L=1;L<=n;L++)for(let R=0;R<=L&&R<n;R++)
 for(let b=0;b<n-R;b++)for(let a=0;a<=b&&a<L;a++){
  const A=Math.max(0,L-b),N=n-b,rows=new Set();
  for(let mask=0;mask<1<<n;mask++){
   const x=Array.from({length:n},(_,i)=>mask>>i&1);
   if(D(x.slice(0,L),a).some(Boolean)||D(x.slice(R),b).some(Boolean))continue;
   const w=D(x,b);if(w.some((v,i)=>v&&(i<A||i>=R)))throw Error("support");
   rows.add(w.join(""));
  }
  if(rows.size!==2**Math.max(0,R-A))throw Error("onto");clips++;
 }
for(let N=1;N<=70;N++)for(let k=0;k<N;k++){
 let a=Array.from({length:N},(_,i)=>+(i===k)),t=0;
 while(a.some(Boolean)){a=D(a,1);t++;}
 if(t!==1+last(k,N-1-k))throw Error("retirement");pulses++;
}
console.log(clips,pulses);
```
