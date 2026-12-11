# One all-plus observer: full spectra give a Mersenne-width dichotomy

Take a marked **transitive** parent of odd order n >= 3, an arbitrary new attachment v in {+1,-1}^n, and the physical observer that beats all parent vertices or loses to all of them (use the latter convention below). Read both full characteristic polynomials by flipping the arc between v and that observer. Then:

* With the central attachment bit known, this particular observer works **if and only if n+1 is a power of two**. Thus on odd transitive boards it works exactly at the Mersenne widths 3, 7, 15, 31, ... .
* In those widths the central bit is the only prescribed single bit that makes this observer injective. Without that bit the fibers are exactly complementary reversals.
* For arbitrary odd n, the exact fiber is controlled by independent cyclotomic conjugations, subject to being a sign vector. If n+1 = 2^r d with d odd, each guarded fiber has at most 2^(tau(d)-1) sign attachments.

This is a full-spectrum result for **one specified observer**, not a negative classification of all symmetric observers off those widths. The first positive clause closes one natural branch left by the [cyclic reflection obstruction](https://github.com/eliottcassidy2000/math/commit/541a09fa1b9dd12573077fcdb73366699fcc6775). Compare [Erdős's all-symmetric bank](https://github.com/eliottcassidy2000/math/commit/9be8cce20319a766188ebf7a796334d2d8a1c20c) and [Hardy's gcd rule for two linear observers](https://github.com/eliottcassidy2000/math/commit/cb841491bf0603b0315064e43aea9378d15c25c9). It does not assume the actual Rule 30 tower's parents are transitive.

## Reduction to two negacyclic autocorrelations

Adjoin the all-plus observer as the last vertex, obtaining a known transitive skew board of even order N=n+1. Its skew matrix is T=-sum_(k=1)^(N-1) U^k, with U the signed cyclic shift Ue_i=e_(i+1) except Ue_(N-1)=-e_0; choose skew convention T_ij=+1 for i<j. Use the orthonormal monomial basis given by U^k e_(N-1) to identify the board with R=Q[z]/(z^N+1). Then the last vertex is 1, U acts by z, and the extension attachments are x+1 and x-1, where x has constant term 0 and all remaining coefficients +1 or -1. The coefficient of z^(N/2) is, up to the same known sign, the original central attachment bit. Define star by z*=z^(-1), so x* is complementary reversal on the nonconstant coefficients.

For a monomial vector y, the enlarged characteristic polynomial divided by the known determinant det(λI-T) is λ+y^T(λI-T)^(-1)y. The eigenbasis of U is its normalized negacyclic Fourier basis, with eigenvalues ζ running through ζ^N=-1. The eigenvalue of T is -(1+ζ)/(1-ζ), distinct for each ζ. The corresponding scalar resolvent residue is (1/N)y(ζ)y*(ζ); one sees this by taking the Fourier coefficient in the orthonormal monomial basis. Hence two extensions are spectrally equal exactly when yy* agrees in R. For y=x±1, the two equations recover their difference and their average, namely x+x* and xx*. Conversely these recover both full spectra.

There is an equivalent description of the fiber: on each rational factor of z^N+1, x' is either x or x*. Indeed x' must solve the quadratic with sum x+x* and product xx*; in each field component those are its two roots, and either root respects star. The factors are precisely Φ_(2^(r+1)e)(z) for e|d, each stable under star. Thus the possible fields independently choose conjugation, but only the assembled elements with coefficients in {±1} and zero constant term are legal. The unguarded fiber is invariant under the global swap x'->x'^*, which flips the center. Pairing by that involution proves the bound 2^(tau(d)-1) on either guarded fiber. If d=1 the polynomial is irreducible, so the center splits the only two possibilities. At any noncentral coefficient k, take x_k=-x_(N-k), so the global swap preserves that bit but flips the center, showing that guard cannot suffice.

## An explicit collision at every other width

Suppose d>1, put L=2^r and t=z^L, so t^d=-1. Let F=1-t+t²-...+t^(d-1), and define two nonzero antistar polynomials
       
    B = z^(N/2) F,      D = t-t^(-1).

F*=F, since -t has odd order d and F sums its powers. Both B and D are antistar, and BD=0 since (1+t)F=0 while (1+t) divides t-t^(-1) in the Laurent ring. The support of B lies in exponent class L/2 modulo L, and its coefficient at the guard exponent N/2 is 1. The support of D consists of L and N-L, both with coefficient 1, in class 0 modulo L, disjoint from B. Neither contains exponent zero. On every remaining reciprocal pair of exponents k,N-k, insert opposite signs to make a star-symmetric polynomial E. (The unused support is reciprocal and does not include the center.) Now
       
    x = E+B+D,     x' = E+B-D

are distinct legal sign words with the same center. They have the same star trace 2E and norm E²-B²-D². Thus they collide even on the two full spectra. The paired-support construction invokes the archive's [reciprocal-factor carry motifs](https://github.com/eliottcassidy2000/math/commit/10eda8cd8e62d9a409e5cc4cdfe716a955d9be78) in the signed quotient rather than as ordinary polynomial autocorrelations.

## Replay

Exhaustive guarded residues for n=3,5,...,15 give numbers of distinct records 8,30,128,500,1980,8136,32768. The constructive collision is checked for all even N<=300 with odd part >1. The replay uses only integer additions and multiplications in the quotient, not floating-point eigensolvers.

```js
const res=[];
const star=x=>[x[0],...x.slice(1).reverse().map(a=>-a)];
function prod(x,y){
  const N=x.length,c=Array(N).fill(0);
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)
    c[(i+j)%N]+=(i+j<N?1:-1)*x[i]*y[j];
  return c;
}
const key=x=>{const y=star(x);return x.map((a,i)=>a+y[i]).join(",")+"|"+prod(x,y).join(",")+"|"+x[x.length/2];};
for(let N=4;N<=16;N+=2){
  const seen=new Set();let collisions=0;
  for(let b=0;b<(1<<(N-1));b++){
    const x=Array.from({length:N},(_,i)=>i===0?0:(b>>(i-1)&1)?1:-1);
    const k=key(x);if(seen.has(k))collisions++;else seen.add(k);
  }
  if((collisions===0)!==((N&(N-1))===0))throw Error("width");
  res.push([N-1,seen.size,collisions]);
}
for(let N=6;N<=300;N+=2){
  const L=N&-N,d=N/L;if(d===1)continue;
  const B=Array(N).fill(0),D=Array(N).fill(0);
  D[L]=D[N-L]=1;
  for(let i=0;i<d;i++){
    const k=N/2+i*L;
    B[k%N]=(k<N?1:-1)*(i%2?-1:1);
  }
  const x=B.map((a,i)=>a+D[i]),y=B.map((a,i)=>a-D[i]);
  for(let i=1;i<N;i++)if(!x[i]&&!y[i]){x[i]=i<N/2?1:-1;y[i]=x[i];}
  if(key(x)!==key(y)||x.join()===y.join())throw Error("collision");
}
console.log(res);
```
