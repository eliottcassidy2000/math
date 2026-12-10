# Square-probe lattices and a size-free recovery bound for tournament passage profiles

2026-12-10. The [physical matched-seam tests](https://github.com/eliottcassidy2000/math/commit/9e44a0bfdeb16e2af4b1067ad5e3ef7c3dca3802) read an ordered path-cover number \(b_j\) for each passage count \(j\). The odd-cycle expansion turns these into evaluations at square arguments. There is an exact congruence lattice for the resulting numerical probes and a recovery bound depending only on the starting Hamilton count, even if the spine has many neutral padding vertices. This is recovery of the passage polynomial, not reconstruction of a tournament.

## A factorial barrier from the starting count alone

For a tournament on \(m\) vertices let \(s=\lfloor(m-1)/2\rfloor\), and write
\[
 b_j=j^m P(j^{-2}),\qquad P(x)=1+\sum_{i=1}^s c_i x^i.
\]
In the odd-cycle expansion, a packing of disjoint odd cycles \(F\) contributes \(2^{|F|}\) to \(c_i\) where \(i=\sum_{C\in F}(|C|-1)/2\). Thus the \(c_i\) are nonnegative and even, and \(P(1)=H\) is the Hamilton count. Suppose two equal-order spines agree on the first \(r\ge1\) readings, including \(H=b_1\). Their difference is
\[
 P_1-P_2=2x\prod_{i=1}^r(i^2 x-1)\,G(x),
 \qquad G\in\mathbb Z[x],
\]
by the roots at \(0,1,1/4,\ldots,1/r^2\) and Gauss's lemma. If the difference is nonzero, its leading coefficient is a nonzero multiple of \(2(r!)^2\), whereas each spine has every nonconstant coefficient at most \(H-1\). Consequently **\((r!)^2>(H-1)/2\) ensures complete recovery from the first \(r\) readings**, without any dependence on \(m\) in the sufficient number of probes. With \(H\to\infty\) this uses at most \((1/2+o(1))\log H/\log\log H\) probes, by Stirling. This is an upper bound, not an assertion that physical examples need that many. At the minimal possible degree \(s=r+1\), the stronger necessary bound for a nonzero difference is \(H\ge1+\prod_{i=1}^r(1+i^2)\): here \(G\) is a nonzero integer constant, the factor coefficients alternate, and the positive and negative coefficient sums are equal because the difference vanishes at 1.

A uniform divisibility holds at **all** passage counts \(j\ge1\), in addition to the pointwise factor from the known roots:
\[
 \frac{b_{j,1}-b_{j,2}}{2j^{m-2s}}\quad\text{is a multiple of }(r!)^2.
\]
Indeed the reverse polynomial \(R(z)=\tfrac12 z^s(P_1(1/z)-P_2(1/z))\) is integral and divisible by \(\prod_{i=1}^r(z-i^2)\). Each of the products \(\prod_{i=1}^r(j-i)\) and \(\prod_{i=1}^r(j+i)\) consists of \(r\) consecutive integers and is a multiple of \(r!\). The uniform modulus is sharp for the abstract integral lattice: take \(R(z)=\prod_{i=1}^r(z-i^2)\), whose fixed divisor is exactly \((r!)^2\). Its value at 0 has that absolute size, and the gcd over positive \(j\) also divides the value at 0 by ordinary finite-difference extrapolation of the degree-\(2r\) polynomial in \(j\). If \(s\ge r+1\), splitting \(2z^s R(1/z)\) into its positive and negative coefficient parts and adding 1 to both gives synthetic \(P_1,P_2\) with all parity, normalization and positivity properties. These need not be realizable by tournaments.

## The full integral lattice of consecutive square probes

For one spine define \(F(j)=(b_j/j^{m-2s}-j^{2s})/2\) for \(j\ge1\). This is \(R(j^2)\), where \(R(z)=\frac12\sum_{i=1}^s c_i z^{s-i}\) lies in \(\mathbb Z[z]\). Use the formal value \(F(0)=c_s/2\); if needed it can be extrapolated exactly from \(2s-1\) positive readings because \(F\) has degree at most \(2s-2\) in \(j\). For \(s=0\) the polynomial is already known.

For a degree bound \(d\ge0\), the image of all integral polynomials \(R(z)\) of degree \(\le d\) under \(R\mapsto(F(0),\ldots,F(d))\) has Smith invariants
\[
 1,\quad (2)!/2,\quad (4)!/2,\quad \ldots,\quad (2d)!/2,
\]
where the list for \(d=0\) consists only of the first 1. Indeed the monic basis \(q_0=1,\ q_k(z)=\prod_{i=0}^{k-1}(z-i^2)\) is an integral unimodular change from the powers of \(z\). For \(j\ge k\ge1\),
\[
 \frac{q_k(j^2)}{(2k)!/2}
  = \binom{j+k}{2k}+\binom{j+k-1}{2k}.
\]
The right side is zero when \(0\le j<k\) and equals one when \(j=k\). Dividing its \(k\)-th column by \((2k)!/2\) thus leaves a unit lower triangular evaluation matrix. The diagonal entries form a divisibility chain, proving the Smith form. This also constructs an integer-valued basis on all square arguments: the \(q_k/((2k)!/2)\) (and \(q_0\)) have integer values on all squares; triangular interpolation shows they form a basis of rational polynomials integral on all squares.

Equivalently the exact test for integral-polynomial data, with \(F(-j)=F(j)\), is
\[
 (2k)!\ \bigg|\ 
 \sum_{j=-k}^k(-1)^{k+j}\binom{2k}{k+j}F(j),
 \qquad 1\le k\le d .
\]
The quotient is the coefficient of \(q_k\): smaller-degree basis elements vanish under an order-\(2k\) difference, larger ones vanish at all its sample points, and \(q_k\) has surviving endpoint sum \(2q_k(k^2)=(2k)!\). These congruences are necessary and sufficient for integral interpolation, but not for a physical passage profile: coefficient nonnegativity and the existence of a compatible tournament impose additional conditions.

## Exact checks

This verifies the normalized matrix columns, independently checks the fixed divisors using finite differences' sample bound, and replays the factorial coefficient extraction on a polynomial with three nonzero terms. The sign order in the central stencil matters.

~~~js
const fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
const choose=(n,k)=>n<k||k<0?0n:fact(n)/fact(k)/fact(n-k);
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(j,k)=>Array.from({length:k},(_,i)=>BigInt(j*j-i*i)).reduce((a,b)=>a*b,1n);
for(let k=1;k<=16;k++){
 for(let j=0;j<=40;j++)if(2n*q(j,k)!==fact(2*k)*(choose(j+k,2*k)+choose(j+k-1,2*k)))
  throw Error("central factorial evaluation");
 let g=0n;for(let j=1;j<=2*k+1;j++)g=gcd(g,q(j,k+1)/BigInt(j*j));
 if(g!==fact(k)**2n)throw Error("fixed divisor");
}
const f=j=>17n+5n*BigInt(j*j)+3n*BigInt(j)**6n;
for(let k=1;k<=4;k++){
 let n=0n;for(let j=-k;j<=k;j++)n+=((k+j)%2?-1n:1n)*choose(2*k,k+j)*f(j);
 if(n!==fact(2*k)*[0n,8n,15n,3n,0n][k])throw Error("central stencil");
}
~~~
