# The signed wheel's interaction order has a limit law

[Euler's mixed two-prime jump](https://github.com/eliottcassidy2000/math/blob/808c6613f036c99a2268f9ccac19ba382163466a/research/euler-gilbreath-two-prime-mixed-rare-jumps.md) isolates an interaction missed by separate readings. The [whole-wheel random-divisor variance](https://github.com/eliottcassidy2000/math/blob/bf5e8c1160427f47426a6531f1d06faaa3504b16/research/gilbreath-wheel-primorial-variance-random-divisor.md) can be sharpened to price **all subsets of interacting primes at once**, with a summable error budget.

Factor the squarefree length register R by CRT. For S⊆{p:p|R}, let E_R(S) be the Fourier energy on frequencies nonzero at exactly the primes in S. This is the squared L² norm of the orthogonal interaction that depends on those prime coordinates jointly. The constant frequency is omitted, so E_R(∅)=0. Put K=ζ(2)−1, A=R/φ(R), and let π_R be the product law that marks each p|R with probability **1/p**. Then

    Σ_S |E_R(S) − A K π_R(S)| = O(1)

uniformly over all squarefree R. Consequently the distribution obtained by sampling an interaction according to its true squared norm differs from π_R by O(φ(R)/R) in total variation as A grows.

Along primorials the interaction order |S| is thus asymptotically normal after centering by Σ_(p|R)1/p and scaling by the square root of Σ_(p|R)(1/p)(1−1/p). This is an energy-weighted law for the length-bias correction, not the number of conflicts in any individual length or prime window.

## Proof: the grid with exactly these live coordinates

Let P_S be the product of primes in S, F(t)=|−log(1−exp(2πit))−exp(2πit)|² with F(0) set to zero, and G(d)=Σ_(1≤j<d) F(j/d). The normalized squared Ramanujan multiplier makes the individual Fourier coordinate nonzero with probability 1/p, independently. Conditional on S, its angle is uniform on the primitive residues of the P_S grid, by CRT. Consequently the conditional F read is

    1/φ(P_S) · Σ_(d|P_S) μ(P_S/d) G(d).

Use the earlier bound G(d)=dK+O(log²(2d)). The main term is K, and the conditional absolute error is O(2^|S| log²(2P_S)/φ(P_S)). This includes S empty by the same absolute bound.

Average this error under π_R. The weight 2^|S|/φ(P_S) has total mass

    (φ(R)/R) ∏_(p|R) (1+2/(p−1)²).

After dividing by its mass the prime inclusion probabilities become 2/((p−1)²+2). Under that tilted product law the first two log moments of P_S are bounded independently of R. Multiplying the mean error by A proves the uniform absolute bound across all subsets, which is stronger than first summing signed errors over S. Normalizing the energies uses the same bound for their total. Finally the independent Bernoulli order has diverging variance along primorials, by the divergence of Σ_p1/p; bounded summands then give the normal limit by Lindeberg. Total variation transfers the limit to the true energy distribution.

The proof turns the named mixed-term test into an orthogonal interacting-prime register, and then uses precisely the same second weighting to price all its seams. It does not infer prime adjacency or a Gilbreath wall.

## Finite illustration

The replay enumerates all frequencies through R=510,510, records each named active set, and compares its true energy to the independent law. The finite deviations can be substantial (at this R the total variation is about 0.361); the theorem is about eventual normalization, not an approximation advertised for small wheels.

```js
console.log((()=>{const P=[2,3,5,7,11,13,17],K=Math.PI**2/6-1;
function F(x){let a=-Math.log(2*Math.sin(Math.PI*x))-Math.cos(2*Math.PI*x),b=Math.PI/2-Math.PI*x-Math.sin(2*Math.PI*x);return a*a+b*b;}
let R=1,rows=[];
for(let t=0;t<P.length;t++){R*=P[t];const en=new Float64Array(1<<(t+1));for(let j=1;j<R;j++){let e=1,mask=0;for(let k=0;k<=t;k++)if(j%P[k]){e/=(P[k]-1)**2;mask|=1<<k;}en[mask]+=e*F(j/R);}
let V=en.reduce((s,x)=>s+x,0),prod=P.slice(0,t+1).reduce((s,p)=>s*p/(p-1),1),tv=0,dev=0,m=0,mb=0;
for(let a=0;a<en.length;a++){let b=1,sz=0;for(let k=0;k<=t;k++){let d=(a>>k)&1;sz+=d;b*=d?1/P[k]:1-1/P[k];}tv+=Math.abs(en[a]/V-b)/2;dev+=Math.abs(en[a]-prod*K*b);m+=sz*en[a]/V;mb+=sz*b;}
rows.push([P[t],R,V,tv,dev,m,mb]);}return rows;})());
```
