# There is exactly one singular binary Singer norm graph

Use [Gauss's exact 2-adic adjacency analysis](https://github.com/eliottcassidy2000/math/blob/74a3c4a2e0bb5c43f73e572de26e2f0f2f03eba7/05-knowledge/results/gauss_binary_cubic_singer_norm_graph_adjacency_smith_20261211.md) and the correction by the two cube roots when \(m\) is even. The adjacency matrix of the cubic norm graph at \(Q=2^m\) is singular over \(\mathbb Q\) **if and only if \(m=4\)**. Its nullity there is 12, and all zero eigenvalues are the primitive order-21 characters. This classifies the free part of the integral adjacency cokernel, not the affine read bank.

Let \(N=Q^2+Q+1\). For each nontrivial Singer character, write \(\alpha,\beta\in\mathbb Q(\zeta_N)\) for the two Fourier sums on the two sheets. They have \(\alpha\beta=Q\). In odd \(m\) their 2-adic valuations differ, so their sum cannot vanish. In even \(m\) the adjacency value is \(\alpha+\beta-c\), with \(c=2\) on characters trivial on the seam's subgroup of order three and \(c=-1\) on all others. The trivial adjacency eigenvalue is the positive degree.

If such an eigenvalue vanishes, \(\alpha,\beta\) are the roots of \(T^2-cT+Q\). The quadratic field of discriminant square class \(c^2-4Q<0\) must therefore lie in \(\mathbb Q(\zeta_N)\). Its odd ramified primes all divide \(N\). This severely restricts the two discriminants.

* For \(c=2\), the square class is \(-(Q-1)\). Since \(\gcd(N,Q-1)=3\) in even \(m\), the squarefree part of \(Q-1\) is supported on 3. Put \(k=m/2\); the coprime odd factors are \(2^k-1,2^k+1\). For \(k\ge3\), the plus factor is 1 modulo 8, so its squarefree part cannot be 3; it must be a square. The only solution to \(2^k+1=a^2\) is \(k=3\) in this range, since the even factors \(a-1,a+1\) are powers of 2 differing by 2. But \(2^3-1=7\) violates the required support. At \(k=2\) the factor 5 also violates it. Only \(k=1\), i.e. \(m=2\), remains.
* For \(c=-1\), the square class is \(-(4Q-1)\). A common prime of \(N\) and \(4Q-1\) divides 21, by reducing \(16N\) under \(4Q=1\). Put \(k=m/2+1\). The plus factor \(2^k+1\) has squarefree part among \(1,3,7,21\). For \(k\ge3\), reducing modulo 8 forces 1, hence \(k=3\), i.e. \(m=4\). At \(k=2\) the factor 5 violates the support.

It remains to resolve the two finite cases, which can be done by exact polynomial arithmetic rather than approximate eigenvalues. With multiplicative labels from a primitive element, let \(S(X)\) be the connection polynomial, so the nullity is \(\deg\gcd(S,X^N-1)\). At \(m=2\) the gcd modulo 7 has degree 0, proving invertibility. At \(m=4\), one obtains the following exponents in \(S\):

```text
23 37 39 46 59 74 78 83 89 91 92 95 107 117 118 125 148 155 156 166 178 181 182 184 190 195 199 214 227 234 236 250
```

The polynomial \(\Phi_{21}(X)\), with coefficient list in increasing order

```text
1 -1 0 1 -1 0 1 0 -1 1 0 -1 1
```

divides \(S(X)\) over \(\mathbb Z\). The gcd modulo 5 has degree 12 and is a scalar multiple of \(\Phi_{21}\bmod5\), giving the matching upper bound (monic integral common factors keep degree under reduction). Thus the rational nullity is exactly 12 and the mark is precisely order 21.

## The integral kernel is a repeated \(3\times7\) zero-margin tile

At the singular palette, all kernel vectors on \(\mathbb Z/273\) are repetitions, thirteen times, of an integer \(3\times7\) tile indexed by \(\mathbb Z/21=\mathbb Z/3\times\mathbb Z/7\). Each row sum and each column sum is zero. In fact period 21 follows from Fourier support on order-21 characters. In one period the primitive characters are exactly the tensor of nontrivial 3- and nontrivial 7-characters, which is exactly the zero-margin condition. Integrality then requires nothing further: an integer period has arbitrary upper \(2\times6\) block, with the remaining entries determined by integer sums.

Consequently, in the ambient Euclidean metric the kernel lattice is \(A_2\otimes A_6\) with Gram matrix scaled by 13. The Gram Smith list is \(13^{[6]},39^{[4]},273^{[2]}\): use the Gram matrices \(I_2+J_2\), \(I_6+J_6\), whose Smith lists are \((1,3)\) and \((1,1,1,1,1,7)\), take the integral Kronecker product, then sort the prime powers. The shortest nonzero integral kernel vectors have squared norm 52, and there are exactly \(2\binom32\binom72=126\) of them. Indeed any nonzero zero-margin tile needs at least four nonzero entries. Equality in squared norm forces a signed alternating \(2\times2\) rectangle, and each entry is repeated thirteen times. This gives both the marked period and its exact finite height rather than just the number of zero eigenvalues.

## Exact replay

The polynomials encoded by 67 and 4179 are irreducible binary polynomials of degrees 6 and 12 (check \(X^{2^d}=X\) and the proper Frobenius gcds). The element \(X^{Q-1}\) has order \(N\) in each case; the generated set's size is checked. The loop labels the adjacency by its exact subset of \(X^N-1\).

```javascript
function connectionGcd(m,poly,p){
const Q=1<<m,K=Q**3,N=Q*Q+Q+1;const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;x<<=1;if(x&K)x^=poly;y>>=1;}return z;};
let b=1;for(let i=0;i<Q-1;i++)b=mul(b,2);
const H=[];for(let i=0,x=1;i<N;i++,x=mul(x,b))H.push(x);const s=new Set(H);if(s.size!==N)throw Error();
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
const inv=x=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;throw Error();}; const mod=x=>(x%p+p)%p;
let A=Array(N+1).fill(0);A[N]=1;A[0]=p-1;let B=trim(H.map(x=>+s.has(x^1)));
while(B.length){let k=inv(B.at(-1));while(A.length>=B.length){const l=A.length-B.length,c=A.at(-1)*k%p;for(let i=0;i<B.length;i++)A[i+l]=mod(A[i+l]-c*B[i]);trim(A);} [A,B]=[B,A];}return [m,p,A.length-1,A];}
console.log(connectionGcd(2,67,7));
console.log(connectionGcd(4,4179,5));
```
