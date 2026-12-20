# A two-fold selector wheel with exponent below one per hidden bit

The [alternating guarded wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/26ed2f76c29620560efe009c5aac4ddb03b5b608/abstract-concepts/gilbreath-two-fold-mixed-guard-wheel-exponent.md) gave exponent 1.887015…, and [the three-block period](https://github.com/eliottcassidy2000/math/blob/1ede1ef75c641ebfcca5f0543995d1f74c08ff15/research/cauchy-gilbreath-three-block-two-fold-wheel.md) gave 1.681443…. A longer heterogeneous period gives **0.96008510125926…**. There is no optimization claim.

Each row \((g,m,d,s)\) means the guarded gap word \((g,m,s-d,s+d,m,h)\), where \(h\) is the next row's guard \(g\) cyclically. The switch reverses the two middle gaps. In this certificate \(m>0,s>d>0\) and
\[
 |g-m|=|h-m|=|m-s|=2d .
\]
The first fold on the local guarded word is either \((2d,d,2d,3d,2d)\) or the reverse, so the second fold is \((d,d,d,d)\) and the boundary comparison sees the same first-fold endpoint. Every switch therefore leaves the full second fold unchanged in any setting with its two guards, including a setting with any choices of neighboring switches. The final guard is retained when truncating a period.

## Exact wheel certificate

A row beginning at offset \(v\) contributes the six full-union sites \(v+(0,g,g+m,g+m+s-d,g+m+s+d,g+m+2s)\). The next row starts at \(v+g+2m+2s\). Thus a period of \(k\) rows gives \(6k\) types \(A\) in \([0,P)\). Those types repeat \(n\) times with only a bounded final correction. For a prime \(p\nmid P\), divide the wheel coordinates by \(P\). Each type then contributes a cyclic integer interval of \(n\) consecutive residues beginning at \(aP^{-1}\bmod p\). The largest gap between starts is \(pG(u)/P+O_P(1)\), where \(G(u)\) is the largest cyclic gap in \(uA\bmod P\) and \(u\equiv-p^{-1}\bmod P\). Coverage occurs up to \(p=(P/G(u))n+O_P(1)\), with the end correction affecting only \(O_P(1)\) per progression near the threshold. By the [fixed-modulus prime number theorem](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2), scaling by all the covering primes gives the full-union admissible span \(\exp((\kappa+o(1))r)\), \(r=kn+O(k)\), with exact coefficient
\[
 \kappa=\frac{1}{k\varphi(P)}\sum_{u\in(\mathbb Z/P)^\times}\frac{P}{G(u)} .
\]
Primes dividing \(P\), and the parity scale for prime gaps, contribute only a fixed factor. For this template \(k=64,\ P=10496,\ \varphi(P)=5120\). The decimal interval below uses rounding each summand downward with step \(10^{-15}\), giving exact integer bounds. No large random search is required to verify this candidate.

~~~js
const rows=[[53,37,8,21],[21,15,3,21],[9,29,10,49],[49,31,9,49],[13,33,10,53],[53,43,5,33],[33,17,8,33],[1,17,8,33],[33,23,5,33],[13,15,1,17],[17,21,2,25],[25,31,3,25],[37,43,3,49],[49,45,2,49],[41,31,5,21],[21,37,8,21],[53,33,10,13],[13,23,5,13],[33,35,1,37],[33,39,3,33],[45,23,11,45],[1,27,13,53],[53,27,13,53],[1,25,12,49],[49,35,7,49],[21,17,2,13],[13,33,10,53],[53,55,1,53],[53,45,4,53],[37,31,3,37],[25,37,6,49],[49,39,5,49],[29,39,5,49],[49,27,11,49],[5,13,4,5],[21,37,8,21],[53,47,3,53],[41,33,4,25],[25,35,5,25],[45,47,1,45],[49,29,10,49],[9,29,10,49],[49,35,7,21],[21,23,1,25],[21,37,8,53],[53,55,1,53],[53,47,3,41],[41,27,7,13],[13,23,5,33],[33,35,1,33],[33,17,8,33],[1,15,7,29],[29,15,7,29],[1,3,1,5],[5,27,11,49],[49,25,12,49],[1,21,10,41],[41,27,7,41],[13,11,1,13],[9,17,4,25],[25,35,5,45],[45,43,1,41],[41,43,1,45],[45,49,2,45]];
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
let p=0,a=[];
for(let i=0;i<rows.length;i++){
 const [g,m,d,s]=rows[i],h=rows[(i+1)%rows.length][0];
 if(!(m>0&&s>d&&d>0&&Math.abs(g-m)===2*d&&Math.abs(h-m)===2*d&&Math.abs(m-s)===2*d))throw Error("guard");
 a.push(...[0,g,g+m,g+m+s-d,g+m+s+d,g+m+2*s].map(x=>p+x));
 p+=g+2*m+2*s;
}
if(new Set(a).size!==384)throw Error("type count");
let lo=0n,N=0;
const scale=10n**15n;
for(let u=1;u<p;u++)if(gcd(u,p)===1){
 const x=a.map(t=>t*u%p).sort((a,b)=>a-b);
 let g=p+x[0]-x.at(-1);
 for(let j=1;j<x.length;j++)g=Math.max(g,x[j]-x[j-1]);
 lo+=BigInt(p)*scale/BigInt(g); N++;
}
const den=scale*BigInt(N*rows.length);
// kappa lies between lo/den and (lo+N)/den.
if(p!==10496||N!==5120||lo!==314600685980637330140n||den!==327680000000000000000n)throw Error("wheel");
if(den<=lo+BigInt(N))throw Error("not below one");
~~~

This produces a **full-union admissible** template, stronger than checking each mask separately. Actual consecutive-prime realization for each mask still uses the prime k-tuple conjecture plus CRT guards at excluded offsets, as in the [shared-selector construction](https://github.com/eliottcassidy2000/math/blob/4c411312994ba681200e6ec8447287adec8bffa3/research/heraclitus-gilbreath-many-shared-selectors-primorial-span.md). The coefficient is below the 3/2 lower exponent for that other fixed geometry because this template has neither its equal spacing nor its two uniform anchor rows. This is not a claim about the leading Gilbreath wall.
