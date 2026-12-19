# The Rule 90 distance marginal: all integer collision moments and the heaviest box

For the half-strip distance law μ, extend [Shannon's two-draw carry calculation](https://github.com/eliottcassidy2000/math/blob/46226a408ab132562daf423b2e3b54708b2c7a4b/research/rule90-strip-distance-marginal-carry-collision.md) to **every integer q≥2**. At dyadic depth n the q-th box moment is a finite (q+1)-state transfer, reducible by reflection to floor(q/2)+1 states. In particular,

    Σ μ(I)^3 = 9·7^(n−1)/27^n for n≥1,
    D₃ = log₂(27/7)/2 ≈ 0.973766,
    D₄ = log₂(81/λ₄)/3 ≈ 0.968293,

where λ₄ is the largest real root of x³−10x²−9x+2. The same marginal's heaviest dyadic box has exact mass **F_(n+2)/3^n**, attained by the first n bits of **2/3**. Thus the local dimension at that point and the limiting high-order exponent are both log₂(3/φ)≈0.890721. These are distinct from the time marginal and from the typical time-conditioned spatial fibers.

## q simultaneous carries

The single-draw unscaled carry matrices for the emitted bit 0 and 1 are the two unit shears, divided by three, from the linked paper. Count j incoming carry-one states among q draws. If all emissions are zero, the j existing ones must remain one, and choose which extra inputs change to one. If all emissions are one, only the existing ones can remain one. Therefore the unscaled count transfer is
`U(q)[i,j] = 1{j≥i} binom(q−i,j−i) + 1{j≤i} binom(i,j)`.
All its entries are positive. The incoming product-fair carries have weight binom(q,i)/2^q; conditioning on all q final carries zero multiplies by 2^q. Consequently the exact box power sum is
`3^(−qn) · [binom(q,i)] U(q)^n e₀`.
The Perron eigenvalue λ_q gives the q-th Rényi dimension log₂(3^q/λ_q)/(q−1). Reflection i↦q−i fixes the transfer and symmetric initial row; average the terminal marker over 0 and q when folding. In the folded quotient the unscaled matrices for q=2,3,4 are respectively

    [[3,2],[2,2]]
    [[3,6],[2,4]]
    [[3,8,6],[2,5,3],[2,4,2]].

The middle matrix has rank one, nonzero eigenvalue 7; the first length moment fixes the prefactor 9. The last gives λ₄ above. This is the spatial q-fold collision event, not q independent measures on a fixed time fiber.

## Fibonacci box and exact extremal local exponent

With q suppressed, begin with integer carry weights (1,1) and apply the two unscaled shears along the reversed binary address. Each update replaces one of the two coordinates by their sum. The final carry-zero coordinate divided by 3^n gives its conditioned box mass. The sorted pair after n steps is bounded componentwise by (F_(n+1),F_(n+2)): the smaller is at most the preceding larger, and the new larger is their sum. Alternating the updates attains both bounds, and taking the last update to the carry-zero coordinate gives the usual binary prefix 1010…. This proves the maximum exactly.

At ξ=2/3 its containing dyadic boxes attain the maximum. A ball of comparable radius contains one such sufficiently fine box and intersects only a bounded number of comparable boxes. Hence its local dimension is the same exponent. No point can have smaller lower local dimension by the global maximum bound. Finally, for real q>1 a box power sum lies between max-mass^q and max-mass^(q−1), by taking one maximum term and bounding the others; hence the high-q dimension limit is the same exponent (in particular along the integer dimensions calculated above).

Archive connections: [the Rule 150 report collision spectrum](https://github.com/eliottcassidy2000/math/blob/7a1bb0b1bda26bc0a03c32eb9c1b28965faf9f25/research/littlewood-rule150-report-address-collision-spectrum.md) motivates separating integer collision orders; [the conditional Stern fibers](https://github.com/eliottcassidy2000/math/blob/ff50fec808d638ac7dcb76db4d0db9457c9ac362/research/rule90-stern-strip-exact-conditional-fibers-and-dimension-spectrum.md) show why distance marginals and fixed-time fibers need not have the same exponents; [the late Rule 90 packet inverse](https://github.com/eliottcassidy2000/math/blob/b8e5aa72d7ad52bc14c5fe75ad4b463b3bfec0ca/research/hadamard-rule90-dyadic-packet-inverse-and-full-jordan-chains.md) gives a complementary instance of recovering the carry state exactly. None of these additive controls implies a fixed-center result for Rule 30.

## Exact finite replay

~~~js

function bin(n,k){if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
const U=(q,i,j)=>(j>=i?bin(q-i,j-i):0n)+(j<=i?bin(i,j):0n);
function reduced(q){
 const m=Math.floor(q/2)+1;let R=[];
 for(let i=0;i<m;i++){const r=[];for(let j=0;j<m;j++)r.push(U(q,i,j)+(j===q-j?0n:U(q,i,q-j)));R.push(r);}
 return R;
}
function wordNumerators(n,x=1n,y=1n){
 if(!n)return [x];
 return wordNumerators(n-1,x,x+y).concat(wordNumerators(n-1,x+y,y));
}
function transfer(q,n){let v=Array.from({length:q+1},(_,i)=>bin(q,i));for(let j=0;j<n;j++)v=v.map((_,b)=>v.reduce((a,x,i)=>a+x*U(q,i,b),0n));return v[0];}
let f=1n,g=1n;
for(let n=0;n<=12;n++){
 const W=wordNumerators(n),M=W.reduce((a,b)=>a>b?a:b);
 if(M!==g)throw Error("max mass");
 for(let q=2;q<=7;q++)if(W.reduce((s,x)=>s+x**BigInt(q),0n)!==transfer(q,n))throw Error("moment "+q+"/"+n);
 [f,g]=[g,f+g];
}
console.log([2,3,4].map(q=>reduced(q).map(r=>r.map(String))));
~~~
