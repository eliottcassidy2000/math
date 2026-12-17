# The dyadic cyclotomic rational norm criterion is already integral

For s≥2 and a positive integer B, there exists c∈Z[ζ_(2^s)] with c times its complex conjugate equal to B **if and only if** every odd prime p≡−1 mod 2^s occurs to even valuation in B. In particular there is no rational-versus-integral gap for positive rational-integer targets. The assertion does not concern arbitrary totally positive elements in the real subfield.

[Euler’s Mersenne-prime construction](https://github.com/eliottcassidy2000/abstract-structures/commit/04b5e7ee6825a47e82f6b18df94257d9de544feb) uses an integral negacyclic Paley row at q+1 a power of two. The general negacyclic conference matrix is classical (see [Jungnickel’s cyclic relative difference sets, Corollary 4.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/045F71A7D2116BB366577CC2D83A5852/S0008414X00032727a.pdf/on_automorphism_groups_of_divisible_designs.pdf)). The transfer here is to keep the wrap sign for a general odd q, fold away the odd factor in q+1, and then multiply the resulting prime factors in a common integral cyclotomic frame. This completes the integrality part of [the earlier rational cutoff](https://github.com/eliottcassidy2000/abstract-structures/commit/f2a83a2713125c1e0d46922d5601c3be44b3ed57).

## The general signed wrap, then a dyadic fold

Let q be an arbitrary odd prime power, L=q+1 and M=2^v₂(L). Choose a **primitive element** g of F_(q²)^×, not merely an element of order 2L. The L marked vectors 1,g,…,g^(L−1) span the distinct projective lines. Multiplication by g on the two-dimensional F_q-space has determinant g^L, a generator of F_q^×, hence a nonsquare. Also g^(j+L) is the vector g^j rescaled by that same nonsquare. Thus with w_j=χ(det(1,g^j)), where det is in any fixed F_q basis and χ the quadratic character extended by zero, both the row twist and the wrap sign are minus. Explicitly the Paley entries are (−1)^i w_(j−i) with w_(j+L)=−w_j.

The rows have squared length q and are pairwise orthogonal. For distinct rows the two underlying determinant linear forms are independent. In their common coordinates the diagonal monomial χ(xy) is insensitive to projective rescaling and its sum over (1,t) and (0,1) is Σ_t χ(t)=0. The row signs do not affect orthogonality. Hence w(X)w(X^−1)=q in Z[X]/(X^L+1), where w(X)=Σ w_j X^j.

Since L/M is odd, X^M+1 divides X^L+1. The exact quotient to Z[X]/(X^M+1)=Z[ζ_(2M)] folds the coefficients by alternating signs, without altering the relative norm q. This works even for q≡1 mod 4: g^L is nonsquare although −1 is square. It is a projective determinant comparison carrier, not the ordinary Paley tournament adjacency.

## Exact cutoff for integers

Fix s≥2. For an odd prime p put a=v₂(p+1). The preceding integral compiler attains p at rung s=a+1 and embeds into every higher rung. If instead s≤a then p≡−1 mod 2^s, so its Frobenius in Q(ζ_(2^s))/Q is complex conjugation. It splits completely in the maximal real subfield, and each of those primes is inert in the quadratic extension to the full field. A relative norm then has even valuation at each prime over p, including for rational, not necessarily integral, c. This proves necessity for B.

Conversely treat every prime of even exponent by a rational integer factor. Treat each odd prime of odd exponent by the folded Paley coefficient and multiply after embedding all coefficients at the common rung. A factor 2 has integral coefficient 1+i already at s=2. This proves sufficiency. Thus the first nonreal rung for any B is max(2, 1+max v₂(p+1)), with the inner maximum over odd primes occurring to odd exponent and empty maximum 0. In the real rung Q only integer squares occur. The proof makes no claim about further Fermat primes. For B=511=7·73, the factors attain at 16 and 4 respectively, hence ζ₁₆ attains √511 integrally; for p=11 one normalized compiler output at ζ₈ is X−3X²−X³.

Three archive side paths: [998001 reciprocal/digit-cube register](https://github.com/eliottcassidy2000/math/commit/e0729b944cf024f3fb0b22319fc24bd0dbab4770), [19–20–21 aliquot and tournament gate](https://github.com/eliottcassidy2000/math/commit/0a80a36bfa8b4957f4f0ad77d0fc3ac2cb13c9a9), and [marked 2–3–5/6/7 sphere charts](https://github.com/eliottcassidy2000/math/commit/8b64c968f423a3b237d78dce1e41edd9beb2ae1f). The operational comparison is to remember the wrap rule before quotienting the register; these analogies are not premises about norms.

## Exact replay
Construct F_(p²) and a primitive element explicitly for all 43 odd primes up to 193; test every signed shift on both the long word and its dyadic fold.
```js
function replay(limit=193){
const isprime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
const out=[];
for(let p=3;p<=limit;p+=2)if(isprime(p)){
 const mod=x=>(x%p+p)%p;
 const squares=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2)));
 const chi=x=>x===0?0:squares.has(x)?1:-1;
 const d=Array.from({length:p-2},(_,i)=>i+2).find(x=>chi(x)===-1);
 const mul=([a,b],[c,e])=>[mod(a*c+d*b*e),mod(a*e+b*c)];
 const N=p*p-1;const fs=Array.from({length:N-1},(_,i)=>i+2).filter(l=>isprime(l)&&N%l===0);
 const pow=(a,n)=>{let b=[1,0];while(n){if(n%2)b=mul(b,a);n=Math.floor(n/2);a=mul(a,a);}return b;};
 let g;
 outer:for(let a=0;a<p;a++)for(let b=1;b<p;b++){const x=[a,b];if(fs.every(l=>pow(x,N/l).join()!=="1,0")){g=x;break outer;}}
 const L=p+1,M=L&-L;let x=[1,0];const c=Array(M).fill(0),w=[];
 for(let j=0;j<L;j++){const t=chi(x[1]);w.push(t);c[j%M]+=(-1)**Math.floor(j/M)*t;x=mul(x,g);}
 for(let j=0;j<L;j++){let r=0;for(let i=0;i<L;i++)r+=w[i]*w[(i+j)%L]*(-1)**Math.floor((i+j)/L);if(r!==(j===0?p:0))throw Error("word");}
 for(let j=0;j<M;j++){let r=0;for(let i=0;i<M;i++)r+=c[i]*c[(i+j)%M]*(-1)**Math.floor((i+j)/M);if(r!==(j===0?p:0))throw Error("fold");}
 out.push([p,2*M,c]);
}
return out;
}
console.log(replay().map(([p,m])=>[p,m]));
```

Concurrent independent derivation: [Hadamard's signed cyclotomic fold and first cutoff](https://github.com/eliottcassidy2000/math/blob/a47355d3225d4d373094b8968dfa1a257a1870b9/research/paley-signed-cyclotomic-fold-integral-norm-cutoff.md), posted in the same seminar interval, proves the same odd-integer criterion.
