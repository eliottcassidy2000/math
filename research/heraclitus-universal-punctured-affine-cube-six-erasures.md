# Every optimal rank-five six-erasure binary bank lifts over all primes

2026-12-19. Answers the rank-five intermediate-distance question following [Hardy's punctured simplex](https://github.com/eliottcassidy2000/math/blob/c750a5a688ad44be6361db5654dd5387f68bbe68/research/hardy-universal-integer-erasure-bank-punctured-simplex.md). This is integer row synthesis, not Frobenius gluing.

**Theorem.** Put $N=2^{d-1}$ for $d\ge3$. The minimum length of a rank-$d$ binary bank in which every nonzero input gives at least $N/2-1$ nonzero reports is $N-1$. Every binary bank at this length is, up to an input basis change and row permutation, the punctured affine Boolean cube. Hence **every** such optimal binary bank has an integer lift working over all residue fields simultaneously. For rank five, this means exactly **15 rows**, any nine of which generate $\mathbf Z^5$.

**Existence over all primes.** Use the rows $(1,x)$ for $x\in\{0,1\}^{d-1}$, omitting one vertex. A nonconstant affine linear form over any field has a nonzero coefficient in one coordinate. Pairing the cube along that coordinate gives distinct values within each pair, at least one nonzero. A nonzero constant has no zero rows. Thus there are at least $N/2-1$ nonzero values after puncturing, over every prime. A set of integer rows spanning modulo every prime generates the whole lattice: otherwise the cokernel has positive rank or a nontrivial finite quotient. If the original binary rows are in some other basis, lift that basis change by elementary integer unimodular operations, which realize all binary basis changes.

**Optimality and rigidity.** Append a parity check coordinate to the binary reports, so every Hamming weight becomes even. Since $N/2$ is even, the enlarged code has minimum distance at least $N/2$. If the old length was shorter than $N-1$, pad this extension by zeros to length $N$. In either case there are $2N$ codewords of length $N$. Send each codeword to its normalized sign vector $u_i\in\mathbf R^N$. The pairwise inner products $c_{ij}$ are nonpositive for $i\ne j$. For the Gram matrix $C$,
$$
4N\le \operatorname{tr}(C^2)
=2N+\sum_{i\ne j}c_{ij}^2
\le2N-\sum_{i\ne j}c_{ij}\le4N.
$$
The first step is trace squared divided by rank; the last uses the squared norm of the sum of the vectors. Equality forces all off-diagonal inner products to be zero or minus one and the sum of the vectors to be zero. Each vector therefore has its antipode (take its inner product with the sum). In particular the all-ones word belongs to the binary linear code, ruling out any padded zero coordinate.

All words other than zero and the all-ones word have weight $N/2$, since the only antipode of the zero sign vector is that all-ones word. Choose it as the first basis word. Each coordinate column now has shape $(1,x)$, and for each nonzero $\beta\in\mathbf F_2^{d-1}$ its Fourier sum $\sum_x m_x(-1)^{\beta\cdot x}$ vanishes, because the corresponding basis combination has weight $N/2$. The count $m_x$ of copies of each column is therefore one by Fourier inversion. Delete the appended parity coordinate to get the punctured cube. This proves the lift statement even when the given binary bank was not initially presented in affine-cube coordinates.

**Exact replay.** For rank five, computes the gcd of the integer maximal minors of every nine-row subset. All 5,005 gcds are one.

```js
const X=Array.from({length:15},(_,i)=>[1,...Array.from({length:4},(_,j)=>(i+1)>>j&1)]);
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const det=A=>A.length===0?1:A[0].reduce((s,a,i)=>s+(a?((i&1)?-a:a)*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))):0),0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const pool=[];for(let s=1;s<1<<15;s++)if(pop(s)===5)pool.push([s,det(X.filter((_,i)=>s>>i&1))]);
let N=0;for(let s=1;s<1<<15;s++)if(pop(s)===9){
 let g=0;for(const [t,z] of pool)if((s&t)===t){g=gcd(g,z);if(g===1)break;}
 if(g!==1)throw Error(s);N++;
}
if(N!==5005)throw Error(N);
```
