# Binary-tail mass collapse survives every fixed prime wheel

[Riemann's dyadic collapse](https://github.com/eliottcassidy2000/math/blob/80508253cee327f61f9c111b6a0c1fb29283cced/research/riemann-gilbreath-binary-tail-dyadic-mass-collapse.md) uses a long constant raw-gap run. Here the raw half-gaps have no run longer than two, and their marked endpoints pass **any prescribed finite prime wheel**, including the terminal append. All first differences are binary until that append. Nevertheless the binary right-edge mass drops from N−1 to 2, for arbitrary dyadic N, and the last fold fails the local binary-tail payment test.

## Arithmetic lift of one parity defect

Let W be the product of the wheel primes. Choose a multiple a≥6 of 6W and N=2^j≥2. Use the periodic half-gap lift g(t) with g(t)=a for even t, g(t)=a+1 for t≡1 mod 4, and g(t)=a−1 for t≡3 mod 4. Start with
```
g(−N+1), …, g(−1), g(0), a.
```
Continue with g(1), …, g(N−1), then append the test half-gap 2a. The duplicate a at the seam is the only repeated adjacent gap. Before the test step all first differences are 1 except the single 0 at the seam.

The marked numbers start at some r and increase by twice each half-gap. Modulo W, all those increments are zero or alternating +2 and −2, also across the seam and including the last increment zero. Hence the marked numbers visit only two residues, separated by 2. For p=2 take the common odd residue; for every odd p|W exclude at most two residues of r. The Chinese remainder theorem gives one r that passes all wheel screens. Since W is fixed, a and the bound 2a may be fixed as N increases.

## Exact right-edge collapse

Let z index the right-edge cells starting from the first-difference row. The constant-one first-difference input has edge polynomial 1 at all lengths. The defect in the newest first-difference cell flips *every* old right-edge coefficient (Pascal's rightmost coefficient is one). Thus the initial actual edge is `1 + 1/(1+z) mod z^N`, over F₂. Each continuation input has new first difference 1. Adding the constant-one reference edge cancels the source term: the defect propagates by multiplication by z/(1+z). After N−1 steps, it equals
```
z^(N−1)/(1+z)^N mod z^(2N−1) = z^(N−1),
```
using (1+z)^N=1+z^N in characteristic two. The actual binary edge is therefore exactly `1 + z^(N−1)`. The test half-gap 2a enters this tail at H=|2a−g(N−1)|≥a−1. Folding against its two 1s gives terminal value H−2≥3. This calculation is integer-valued as well as binary-valued: only the pre-test tape is propagated by XOR, and the final height never drops below one.

## What the prime-tuple hypothesis would and would not give

For any **fixed N**, include in W all primes at most the number of marked endpoints. The wheel argument then makes the translate tuple admissible for all primes: a larger prime cannot have its full residue system covered by the smaller number of marks. One can also assign a distinct prime larger than the tape's span to each unmarked integer offset between the endpoints, and impose divisibility at that offset by CRT. None of these new primes divides a marked position on that progression. Consequently the marked linear forms are still jointly admissible (for primes not dividing the progression modulus their forbidden residue set has size at most the number of marks). Under [Dickson's prime-tuples hypothesis](https://arxiv.org/abs/1311.7003), arbitrarily large translates on this progression would realize the entire packet as consecutive primes, not just marked primes with possible interlopers. This last implication is **conditional** and picks a depending on N; it does not assert arbitrarily long genuine prime packets at one fixed gap cap.

Even such a consecutive-prime packet would give only a failure of a *truncated* triangle started at the first prime of the packet. The Gilbreath wall begins at the actual initial prime 2. Earlier rows or cells may restore it. The obstruction is to attempts that replace prime adjacency with a fixed wheel plus a bounded raw-gap run, or that expect the same local mass claim on every admissible prime packet.

## Replay (direct absolute differences)
```js
const edge=L=>{let q=L.slice(),r=[];while(q.length){
 r.push(q.at(-1));q=q.slice(1).map((x,j)=>Math.abs(x-q[j]));
}return r;};
const gcd=(x,y)=>y?gcd(y,x%y):x;
for(const W of [6,30,210])for(const N of [2,4,8,16,64,256]){
 const a=6*W,g=t=>t%2===0?a:((t%4+4)%4===1?a+1:a-1);
 const pre=Array.from({length:N},(_,i)=>g(i-N+1)).concat(a);
 const old=pre.concat(Array.from({length:N-1},(_,i)=>g(i+1)));
 const x=edge(pre).slice(1), y=edge(old).slice(1);
 if(x.reduce((s,t)=>s+t,0)!==N-1||old.some((v,i)=>i&&Math.abs(v-old[i-1])>1)
 ||y.some((v,i)=>v!==+(i===0||i===N-1)))throw Error("edge");
 const full=old.concat(2*a);
 if(full.some((v,i)=>i>=2&&v===full[i-1]&&v===full[i-2])
 ||edge(full).at(-1)!==2*a-old.at(-1)-2)throw Error("append");
 // The first nonzero offset can have either sign; find a wheel phase.
 const marks=[0];for(const h of full)marks.push((marks.at(-1)+2*h)%W);
 if(new Set(marks).size!==2||
 !Array.from({length:W},(_,r)=>r).some(r=>marks.every(x=>gcd(r+x,W)===1)))throw Error("wheel");
}
```

## Consequence for a fixed-width certificate on the genuine prime tape (conditional)

If the consecutive packet above is realized, then just before the final append the first 2N entries of the global old right edge are exactly the entries computed on the packet: a cell at depth k depends only on the last k+1 half-gaps. Their sum is g(N−1)+2≤a+3. The next half-gap is 2a, so 1+S_(2N)≤a+4<2a. Thus even the **next-gap-only** mass certificate requires more than 2N entries of the actual global edge. Under Dickson, the required prefix width is unbounded at arbitrarily large prime endpoints, independent of whether the global conjecture is true. This is a lower bound on that certificate, not a lower bound on the complexity of verifying a prime append by all methods.

The local fold exits at H−2. Since one inherited driver x can decrease the current height by at most x, reaching terminal 0 or 1 requires strictly earlier history of total mass at least H−3. [Cauchy's actual block at 23,857](https://github.com/eliottcassidy2000/math/blob/93ac4285196515057c6ac9ae7774fb85027481de/research/cauchy-gilbreath-consecutive-prime-local-reset-fails-at-23857.md) provides a finite example of this distinction between the local packet and inherited correction.
