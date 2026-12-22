# Exact degree-four arc phase set

Consider degree at most four binomial polynomials f(j) in R/Z with f(0)=0 and circular norm ≤3/25 for every nonnegative integer j, as in [Hadamard's denominator theorem](https://github.com/eliottcassidy2000/math/commit/2a745995e35c563e87762796a96edfee4d25292a). The entire set consists of seventeen phases. Nine have denominator dividing 9, with possible first four values equal to
    (a,b,0,a)/9, a,b in {−1,0,1}.
The remaining two are ±[j odd]/16. The six remaining phases combine a single-sign 3-primary phase with the opposite-sign nonzero 2-primary phase, and have denominator 144.

Proof and finite certificate. Hadamard's theorem bounds the 2-primary denominator by 512 and the 3-primary denominator by 81. At any p>4, a nonzero primary polynomial has denominator p and ordinary degree e≤4 over F_p. The [Weil bound for polynomial exponential sums](https://doi.org/10.1073/pnas.34.5.204) bounds the normalized average by (e−1)/sqrt(p), while the arc assumption gives real part at least cos(6π/25)>2/3. Hence p≤20 (and degree one gives zero average). The finite replay then needs only 512,81,5,7,11,13,17,19, not all primes in the generic elementary bound. It lists the first four values; the vanishing fifth finite difference fixes all later values. The step bound 24q used in replay is a period, since binom(24q,j) is a multiple of q for 1≤j≤4. The p-primary projections themselves meet the arc bound by CRT isolation using f(0)=0.

```js
function phases(q){const w=Math.floor(3*q/25),R=[];for(let a=-w;a<=w;a++)for(let b=-w;b<=w;b++)for(let c=-w;c<=w;c++)for(let d=-w;d<=w;d++){
let A=0,B=a,C=b,D=c,E=d,j=5;
for(;j<24*q;j++){let F=(5*E-10*D+10*C-5*B+A)%q;if(F>w&&F<q-w||F< -w&&F> -q+w)break;
if(F>w)F-=q;if(F< -w)F+=q;A=B;B=C;C=D;D=E;E=F;}
if(j===24*q)R.push([a,b,c,d]);}return R;}
let E=[[-1,-1,0,-1],[-1,0,0,-1],[-1,1,0,-1],[0,-1,0,0],[0,0,0,0],[0,1,0,0],[1,-1,0,1],[1,0,0,1],[1,1,0,1]];
if(JSON.stringify(phases(512))!=="[[-32,0,-32,0],[0,0,0,0],[32,0,32,0]]")throw Error("2-part");
if(JSON.stringify(phases(81))!==JSON.stringify(E.map(o=>o.map(x=>9*x))))throw Error("3-part");
for(let q of [5,7,11,13,17,19])if(JSON.stringify(phases(q))!=="[[0,0,0,0]]")throw Error(q);
```

The nine 3-primary phases have value sets {0} (once), {0,1/9} or {0,−1/9} (six altogether), and {0,1/9,−1/9} (twice), verified by the same recurrence for a full period. Their periods are odd, whereas the nonzero 2-primary parts are +/-[j odd]/16. Thus by CRT all combinations of their actual values occur. Same-sign 1/9 and 1/16 violate the arc condition, and opposite signs never do. The six admissible mixed phases therefore give exactly 9+2+6=17 phases in total.

Archive: [Collatz affine nilpotent clock](https://github.com/eliottcassidy2000/math/commit/9c3a66ccddb72119c578f08814352c61564a7b60), [ramification/Pisano shell tower](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b), and [prime-sheet integral seams](https://github.com/eliottcassidy2000/math/commit/2a78856b7bcf6b912074be9c3482d467306fe81f). This classifies the model's phase set only, not an approximation theorem for pi.
