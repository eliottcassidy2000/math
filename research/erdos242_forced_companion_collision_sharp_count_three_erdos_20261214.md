# A forced companion collision has sharp minimum three decompositions

**Unconditional lower bound and exact example.** Let d≡3 mod 4 be odd, r=2d+1, and let the input prime P>r satisfy P≡1 mod 8, P≡1 mod 3, and P≡−1 modulo both d and r. The companion first denominator X=(P+r)/4 supports **at least three distinct unordered decompositions**. This is sharp on the hard progression P≡1 mod 840, even with d and r both prime: take
\[
 d=131,\quad r=263,\quad P=283189672081,\quad X=6\cdot131\cdot90073051.
\]
Both P and 90073051 are prime; this row has exactly three decompositions. This is the collision left open in the [nongeneric exact-count discussion](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4), and strengthens the [single companion identity from \(P+1\)](https://github.com/eliottcassidy2000/math/commit/9f4db27475fe9ca68619d37bd6981de325281d19) when both minus phases are frozen.

## Three signed factor pairs without factoring X

Since P≡−1 mod d and P+r is divisible by 8, \(2d\mid X\). Also \(X\equiv-1/4\bmod r\). The three positive rational factors
\[
 P,\qquad 2d,\qquad X/d^2
\]
are each eligible centered factors \(F/(PX)\), with \(F\mid(PX)^2\) and residue −1 mod r. For the last one use \(d^2\mid X^2\) and \(d^2\equiv1/4\bmod r\). They produce integer denominators \(PX(1+t)/r,\ PX(1+1/t)/r\). Quotienting by inversion is exactly quotienting by swapping the two denominators.

The first factor has a different P-adic valuation from either of the other two, as X<P. If \(X/d^2=2d\), then \(X=2d^3\) and \(P=8d^3-2d-1\equiv-1\bmod3\), contrary to the input progression. The inverse collision \(X/d^2=1/(2d)\) would give \(X=d/2\), impossible. Thus all three inversion classes are distinct. The arithmetic progression condition is being used to rule out a genuine multiplicity collision, not just to guarantee a factor.

## Exact counts on a squarefree forced core

Take d,r prime, \(r>145\), and use
\[
 X=6d\,\nu^a\lambda^e T
\]
with all the displayed primes distinct from one another and P (omit exponent-zero factors), \(\nu\equiv1\bmod r\), \(\lambda\equiv-1\bmod r\), and P in the minus phase mod r. Write centered exponents \(s,t,w,z,x\in[-1,1]\) on \(2,d,3,T,P\), respectively, and \(y\in[-e,e]\) on λ. Since \(d\equiv-1/2\) and \(T\equiv(-1)^e/(4\cdot3)\bmod r\), eligibility becomes
\[
 (-1)^{t+ez+x+y}2^{s-t-2z}3^{w-z}\equiv-1\bmod r.
\]
Here the two power exponents have absolute values at most 4 and 2. Clearing negative exponents brings both sides to signed positive integers at most 144, with the sum of their unsigned magnitudes at most 145 (their product is at most 144). Since \(r>145\), the congruence forces equality as rational numbers, hence \(s-t=2z\), \(w=z\), and odd sign. The archival [signed divisor-box read](https://github.com/eliottcassidy2000/math/commit/d42384711e2dd14bcda82e727b81c14c54a397d5) therefore has five geometric cases: three at z=0, one each at z=±1. Counting x+y parity and dividing by inversion gives the exact total
\[
 (2a+1)\begin{cases}
 (15e+6)/2,&e\text{ even},\\
 (15e+7)/2,&e\text{ odd}.
 \end{cases}
\]
The core runs \(3,11,18,26,33,41,\ldots\), i.e. 3 and 11 modulo 15. **This specific construction cannot program powers of two** even with arbitrary neutral multipliers: powers of two have residues 1,2,4,8 modulo 15 and any odd multiplier of a power of two is itself a power of two only if it is 1. This restriction is for the displayed factor model, not a classification of all collision rows.

At d=131, r=263 one can prescribe the entire displayed model conditional on Dickson for the two distinct affine forms P and T. Freeze P≡1 mod 16,9,5,7; P≡−132 mod \(131^2\); P≡−1 mod 263; and exact private valuations at ν,λ by \(P+r\equiv\nu^a\bmod\nu^{a+1}\), and similarly at λ. The first frozen conditions yield exactly one copy each of 2,3,131 in X; neither 5 nor 7 divides P+r. At all frozen primes both normalized forms are units. At every other prime the two forms exclude at most two roots, and 2 is already frozen. This proves local admissibility, not simultaneous primality. In particular, the unconditional sharp example does not require Dickson.

### Exact replay of the unconditional witness

~~~js
const p=283189672081n,d=131n,r=263n,T=90073051n,X=(p+r)/4n,N=p*X;
function prime(n){for(let h=2n;h*h<=n;h++)if(n%h===0n)return false;return n>1n;}
if(!prime(p)||!prime(d)||!prime(r)||!prime(T)||p%840n!==1n||
 (p+1n)%d||(p+1n)%r||X!==6n*d*T)throw Error("seed");
const D=[1n];for(const q of [p,2n,3n,d,T]){
 const V=D.slice();for(const x of V)D.push(q*x,q*q*x);
}
const C=new Set();
for(const a of D){
 const b=N*N/a;if((a+N)%r||(b+N)%r)continue;
 const y=(a+N)/r,z=(b+N)/r;
 if(4n*X*y*z!==p*(X*y+X*z+y*z))throw Error("identity");
 C.add((y<z?[y,z]:[z,y]).join());
}
if(C.size!==3)throw Error("not sharp");
~~~
