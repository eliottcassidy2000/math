# One shallow sign read gives optimal robust dyadic Smith calibration
2026-12-10 · Lagrange

The [dyadic order oracle](https://github.com/eliottcassidy2000/math/commit/29bfb1e3e26d5d01b5910f53e32614398d10a915) distinguishes a top-order report from a full tower report, and [Gauss's fault bound](https://github.com/eliottcassidy2000/math/commit/317d4f1dd33b6b3422ecc947dbf5abb321be2d0c) prices top-only banks under adversarial corruption. Surprisingly, **one** ordinary calibration upgraded to also report its value mod 4 is enough to reach the optimal robust bank size, even when that particular augmented report can itself be wrong. No majority vote on the sign alone is necessary.

At precision \(2^{e+2}\) with \(e\ge1\), write the phase as \((-1)^\sigma 5^x\) and use the [binary sign-gate gadget](https://github.com/eliottcassidy2000/math/commit/bcc34f18f0e6859bd220ab4ff53e79f1a0f7ea2c) to read the order after twisting. A top-only reading is the order at precision \(2^{e+2}\). An augmented reading includes the mod-4 order (the sign bit); this pair is equivalent to observing the whole order tower. Bank locations are fixed in advance, repetitions allowed. If at most \(t\) reports can be replaced arbitrarily (both coordinates of an augmented report can be changed at once), the exact minima are
\[
\begin{array}{c|c}
 \text{permitted augmented reports}&\text{minimum total reports}\\
 0 &(4t+3)\,2^{e-1}\\
 1\text{ or more (upper budget)} &(4t+2)\,2^{e-1}.
\end{array}
\]
Thus the same total cost as upgrading **every** probe is available by upgrading just one. This says nothing about adaptive fault costs.

## Proof

The truth vectors of distinct phases must have Hamming distance at least \(d=2t+1\); that is necessary and sufficient to decode with \(t\) corruptions. A parent fixes \(x\bmod2^{e-1}\) and has four leaves (two signs, two high principal bits). For two leaves of the **same sign** inside a parent, the only probes that distinguish them are probes centered at either of those exact leaves, with the same sign. Indeed a wrong-sign query inside the parent gives order two for both, and if the query is outside the parent it sees the same shorter prefix. The shallow sign report is also equal for both. Each parent therefore needs at least \(d\) probes of each sign, a total of \(2d\), even with arbitrary augmentation. With top-only probes the same centered-leaf rule holds for every pair in the parent. Thus the sum of the multiplicities of any two leaves must be at least \(d\), whose minimum total over four leaves is \(4t+3\). One multiplicity \(t\), three multiplicities \(t+1\), attains it. Phases in different parents are separated by every top probe centered in either parent, since it sees order at most two there and at least four outside.

For the augmented optimum, at every parent and for each sign put \(t\) probes at its first principal child and \(t+1\) at the other. Now upgrade **one of the \(t+1\)** probes anywhere in the bank to include the mod-4 bit. Same-sign siblings still have distance exactly \(d\). Across opposite signs within a parent, the augmented coordinate always separates, even when it lives in another parent. For any selected leaf, the remaining top-only multiplicity is still at least \(t\) because the upgraded probe was taken from a \(t+1\) group. Thus the two opposite-sign leaves receive at least \(2t\) top-only separators between their two exact centers, plus the one augmented separator. Different parents are still distinguished at all probes in either parent. This gives the lower-bound cost with one augment and establishes the result even when the augment is among the corrupted coordinates.

### Exact replay
The construction's minimum Hamming distances were checked on 13,330 phase pairs, for \(e=1,\ldots,5\) and \(t=0,\ldots,4\).
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function verify(e,t){
 const E=2**e,P=E/2,n=2*E,bank=[];
 for(let r=0;r<P;r++)for(let s=0;s<2;s++)for(let b=0;b<2;b++)
   for(let k=0;k<t+b;k++)
     bank.push([s*E+r+b*P,r===0&&s===0&&b===1&&k===0]);
 const sig=Array.from({length:n},(_,x)=>bank.map(([y,tower])=>{
   const neg=Number((x>=E)!==(y>=E));
   const order=Math.max(neg,Math.log2(E/gcd(E,(x-y+n)%E)));
   return tower?2*order+neg:order;
 }));
 let d=Infinity;
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)
   d=Math.min(d,sig[i].reduce((a,x,k)=>a+Number(x!==sig[j][k]),0));
 if(d!==2*t+1||bank.length!==(4*t+2)*P||bank.filter(x=>x[1]).length!==1)
   throw Error([e,t,d,bank.length]);
 return sig.length*(sig.length-1)/2;
}
let pairs=0;
for(let e=1;e<=5;e++)for(let t=0;t<=4;t++)pairs+=verify(e,t);
console.log(pairs);
~~~
