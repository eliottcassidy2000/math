# Five four-simplex summands are necessary and sufficient locally
December 10, 2026. The [earlier simplex local construction](fermat_bott_simplex_pollock_20261209.md) gave seven summands uniformly for four-simplex numbers and exhibited a global seven-term failure at 64. The exact uniform local number is instead **five**, for \(B(n)=\binom n4\). Four already fail modulo 25. Outside 5, at most three suffice at every prime power.

## The leading-prime gate and its singular occupied slot

In general take any odd prime \(p\) and \(B_p(n)=\binom n{p-1}\). Its denominator is a \(p\)-adic unit. Modulo \(p\) it is 1 at \(n=-1\) and 0 at the other \(p-1\) inputs, all of which are simple roots. At the occupied input, the derivative is zero:
\[
 B_p'(-1)\equiv B_p(-1)\sum_{j=1}^{p-1}j^{-1}\equiv0\pmod p .
\]
Consequently all inputs \(n\equiv p-1\bmod p\) give \(B_p(n)\equiv B_p(p-1)=1\bmod p^2\). A sum of at most \(p-1\) terms congruent to \(p-1\bmod p\) must use all \(p-1\) occupied inputs, so its only lift modulo \(p^2\) is \(p-1\) itself. Thus \(2p-1\bmod p^2\) is an obstruction. Conversely any residue modulo \(p\) is a sum of the required number of occupied inputs (between zero and \(p-1\)) plus a simple zero. Pad with more zeros to use \(p\) terms. The simple zero slot lifts the sum to any target modulo any \(p^a\) by Hensel. The local budget at this prime is exactly \(p-1\) modulo \(p\), and exactly \(p\) at every higher power. At \(p=3\) this is the triangular obstruction; at \(p=5\) it proves the four-simplex lower bound, with witness \(9\bmod25\), and the five-slot upper bound.

## The other primes for four-simplex numbers

At 2 use \(B(4z)=z(4z-1)(2z-1)(4z-3)/3\), a unit-derivative linear polynomial modulo 2. At 3 use \(B(3z+1)=z(3z+1)(3z-1)(3z-2)/8\), likewise linear with unit derivative modulo 3. Both give bijective branches at all powers of the indicated prime.

For \(p\ge7\), putting \(x=2n-3\) makes \(384B(n)=(x^2-5)^2-16\). It suffices to analyze \(F(x)=(x^2-5)^2\), since the invertible affine change of values preserves every fixed-size sum question. Write \(A=F(\mathbb F_p)\), and \(A_{\rm reg}\) for values with a simple preimage. If \(Q\) is the set of squares including zero, the only collisions on \(Q\) under \(q\mapsto(q-5)^2\) come from \(q\leftrightarrow10-q\). Counting \(x^2+y^2=10\) gives
\[
 |A|=\frac{3p+4+\chi(-1)-4\,{\bf1}_{10\in Q}+4\,{\bf1}_{5\in Q}}8.
\]
Indeed the nonzero-level conic has \(p-\chi(-1)\) points, from the split product or nonsplit norm description. Normally each ordered pair of square values contributes four roots; if \(10\) is a square the two axial pairs contribute two each. When dividing the overlap by two, add back half its fixed point \(q=5\) if present. Also \(|A_{\rm reg}|\ge |A|-2\), because \(F'(x)=4x(x^2-5)\) restricts critical values to \(25,0\). The iterated Cauchy–Davenport bound gives \(A+A+A_{\rm reg}=\mathbb F_p\) for \(p\ge37\), since \(3|A|-4\ge (9p-35)/8\ge p\). The remaining fixed primes give the same result by the following exact field check:
~~~js
for(const p of [7,11,13,17,19,23,29,31]){
  const m=x=>(x%p+p)%p;
  const A=new Set(),S=new Set();
  for(let x=0;x<p;x++){
    const f=m((x*x-5)**2);
    A.add(f); if(m(4*x*(x*x-5))) S.add(f);
  }
  const B=new Set();
  for(const a of A)for(const b of A)for(const c of S)B.add(m(a+b+c));
  if(B.size!==p) throw Error(p);
}
~~~
Hensel lifts the regular summand and leaves the other two fixed. For an arbitrary modulus, pad to five slots locally and use CRT on the five input congruences, taking \(a+v_p(24)\) input digits when \(p^a\) is required for the value. These input progressions allow arbitrarily large positive indices, so there is no dependence on actually using zero as an integer summand.

Thus the local number drops from seven to five, while 64 still needs eight summands as a literal integer. The \(p^2\) obstruction illustrates why a mod-\(p\) sumset can look complete one slot too early: the only occupied residue at the leading prime has no first derivative.
