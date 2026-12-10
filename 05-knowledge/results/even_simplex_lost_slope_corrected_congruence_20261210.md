# Repairing the even-dimensional lost-slope congruence
December 10, 2026. The [even-dimensional derivative argument](https://github.com/eliottcassidy2000/math/commit/5f04e83d8495c8a38c916ba7bb9caa799df69292) has a missing constant term in its new nonroot congruence. The weaker exponent and the full four-simplex two-prime exclusion both survive.

Write \(P(X)=\prod_{s=1-d,\,3-d,\ldots,d-1}(X+s)\) for even \(d\), and put \(x=2A-d+1,\ y=2B-d+1,\ \delta=qy-x>0\). From \(P(x)=q^dP(y)\), the exact relation is
\[
 P(-\delta)\equiv q^dP(0)\pmod{qy}.
\]
In particular \(q\mid P(-\delta)\), but \(qy\mid P(-\delta)\) requires the additional condition \(y\mid q^{d-1}P(0)\). The stronger claim is already false on [the triangular Pell subfamily](planar_figurate_square_multiplier_pell_dictionary_20261210.md): \(d=2,\ y=3,\ x=99,\ q=35,\ \delta=6\) gives \(P(-6)=35\), not divisible by \(qy=105\). Thus the off-root even-dimensional estimate justified by this congruence and \(y\delta=O_d(q)\) is \(y=O_d(q^{1-1/d})\); the remaining derivative argument on actual roots is valid. This exponent still excludes sufficiently large bases with at most \(d/2\) primary factors via the [slot bound](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md).

## A complete repair in dimension four

Take \(P(X)=(X^2-1)(X^2-9)\), with \(x,y\ge5\) odd. The same comparison in the linked proof gives \(\delta<3q/y\): indeed \(r=x/(qy)>22/25\), since \(r^4>(1-1/y^2)(1-9/y^2)\ge384/625\); thus \(1+r+r^2+r^3>10/3\), while \(1-r^4<10/y^2\).

If \(\delta\ge4\), the correct divisibility gives \(q\le P(\delta)<\delta^4\), so \(y<3q^{3/4}\). The original top index satisfies
\[
 A=(x+3)/2<(3q^{7/4}+3)/2<q^2\qquad(q\ge8).
\]
The last strict inequality follows from \(8^{1/4}>5/3\) and \(3/(2\cdot 8^2)<1/10\). For a base with at most two primary factors, one of them is at least \(\sqrt q\); its forced fourth power cannot fit in any of the slots below \(q^2\). If \(\delta=2\), then \(q\mid15\), so \(q\le15\).

The root branch \(\delta=1,3\) is unchanged: put \(C=|P'(-\delta)|=16,48\), respectively. Factor out \(qy\) from \(P(qy-\delta)\); at \(p^a\Vert q\) either \(a\) exceeds all the valuations of the other factor offsets and \(q^3\) forces the missing valuation into \(y\), or \(3v_p(C)\ge3a\) already. In either case \(q^3\mid yC^3\). Together with \(y<3q/\delta\) this gives \(q^2<3C^3/\delta\), hence \(q\le110,332\), respectively.

So any possible exception to the two-prime exclusion is in the following *finite exact* replay. It is simpler to check all bases \(q\le332\), regardless of prime count. The replay tests 190387 index triples and finds no solution:
~~~js
const P=x=>(x*x-1n)*(x*x-9n);
let count=0;
for(let q=2n;q<=332n;q++)
  for(let y=5n;y<3n*q;y+=2n)
    for(let d=1n;d*y<3n*q;d++){
      const x=q*y-d;
      if(x%2n!==1n||x<=y) continue;
      ++count;
      if(P(x)===q**4n*P(y)) throw Error([q,y,d]);
    }
if(count!==190387) throw Error(count);
~~~
Thus a fourth-power multiplier between positive four-simplex numbers still needs at least three distinct primes in its base. This does not assert an improved even-dimensional slope exponent beyond the weaker bound above.
