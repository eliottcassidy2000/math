# Exact height cost of a rank-one Gilbreath plateau packet

The [sharp width-18 certificates and twin-prime obstruction](https://github.com/eliottcassidy2000/math/blob/e1b166789cbfe271bc8e3ec1e20d7a0860951f25/research/gilbreath-all-prime-width-eighteen-plateau-through-fourteen-moments.md) force the top-row displacement to be $\pm2(1-X)^m$ on the free slots at plateau endpoints $m=2^k-2$, $n=m+4$. This gives a stronger height bound than the largest individual displacement: the whole negative variation is charged to increasingness. For $m\ge2$ even, the least possible common endpoint for increasing odd-tailed integer rows with that displacement, before checking comparisons, is exactly
$$
2^{m+1}+2m+7.
$$
The *smaller* member of the terminal twin pair is at least $2^{m+1}+2m+3$; thus the paired primes are forced past the full binary mass, not just its largest central binomial term.

## Proof

Exchange the two rows if necessary and put $\Delta=B-A$ with $\Delta_0=\Delta_1=\Delta_{m+3}=0$ and $\Delta_{j+2}=2(-1)^j\binom mj$ for $0\le j\le m$. At each step after the pinned 3 the exact minimal increment of row $A$ is
$$
A_i-A_{i-1}\ge 2+\max(0,\Delta_{i-1}-\Delta_i),
$$
because its increment and the corresponding increment of $B$ are both positive even integers. The sum of the downward variation, including the final return to zero, is half the total variation, hence $\sum_j|\Delta_{j+2}|=2^{m+1}$: consecutive nonzero coefficients have opposite signs. Summing all $m+2$ increments yields the bound, and taking each at equality gives strictly increasing odd rows, so the bound is exact without further constraints. The final decrement of $\Delta$ is 2, so the smaller last-free entry is at least the endpoint lower bound minus four (apply the same increment bound through just the last-free slot). No claim is made that the extremal integer rows have a shared sign sheet or prime coordinates.

## A marked prime wheel strengthens the bound without searching a triangle

For a finite bank of odd primes, restrict $A_i$ to odd integers such that neither $A_i$ nor $A_i+\Delta_i$ is divisible by a bank prime unless equal to it. Greedily take the smallest eligible $A_i$ satisfying the displayed minimum gap. With the displacement kept fixed, every eligible next value must merely exceed the previous value by this prescribed gap. Induction therefore proves that the greedy row minimizes each individual coordinate simultaneously, so its endpoint is an exact minimum *in the wheel model*. The exceptions for equal primes are included. A residue class remains available modulo each odd bank prime (at most two forbidden), so the greedy process terminates.

With the bank through 31, endpoint lower bounds for moment orders 2, 6, 14, 30 are 37, 191, 32,983, 2,147,483,939. For order 14 the certified prime witness in the linked note is much higher; comparison-sheet and primality constraints may add to this lower bound. The $2^{m+1}$ term is the Pascal packet's entire mass measured as a path budget, complementary to the [named support counts](https://github.com/eliottcassidy2000/math/blob/edffdba0bfcdb8007a52d4bf5cbedc38c48aee0b/research/gilbreath-minimum-stencil-dyadic-support-census.md) that only read one surviving bit.

~~~js
function bound(m, P){
 const free=m+1, D=[0n,0n];let b=1n;
 for(let k=0;k<=m;k++){D.push((k%2?-2n:2n)*b);b=b*BigInt(m-k)/BigInt(k+1)}
 D.push(0n);let A=[2n,3n],base=3n;
 for(let i=2;i<D.length;i++){
   let d=D[i-1]-D[i];let floor=2n+(d>0n?d:0n);base+=floor;
   let a=A.at(-1)+floor;
   while(P.some(p=>(a!==p&&a%p===0n)||(a+D[i]!==p&&(a+D[i])%p===0n)))a+=2n;
   A.push(a)
 }
 return {m,parity:String(base),wheel:String(A.at(-1))}
}
for(let m of [2,6,14,30,62]) console.log(bound(m,[3n,5n,7n,11n,13n,17n,19n,23n,29n,31n]));
~~~
