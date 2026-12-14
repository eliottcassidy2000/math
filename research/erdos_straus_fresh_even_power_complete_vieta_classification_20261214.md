# All large fresh even powers in the Type II prefix are Lucas-prime squares

The [fixed +1 prefix criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) says that a terminal row Y with \(D=mY-1\) succeeds exactly when there are coprime integers \(a,c>0\) with \(ac\mid Y\) and \(g\mid a+c\), where \(g=\gcd(D,\operatorname{lcm}_{1\le v<Y}(mv-1))\). The earlier [quadratic-character obstruction](https://github.com/eliottcassidy2000/math/blob/dec91911977d43dc506cf1b662a5345b02e6a0c0/research/erdos_straus_fresh_even_powers_quadratic_character_20261214.md) excludes even powers at m=4, and [Ramanujan's Lucas lane](https://github.com/eliottcassidy2000/math/blob/b53f010165dab73c2013785c31adc3a114c2a668/research/ramanujan_erdos_straus_fresh_squares_lucas_and_mod3_obstruction_20261214.md) finds squares at m=5 under full product and minimal sum. The descent below forces those two assumptions and forces m=5, independently of a quadratic-character obstruction.

**Theorem.** For \(m\ge4\), suppose a successful row ends in a fresh prime power \(q^{2e}\Vert D\), and \(Q=q^e>m\). Then \(m=5\), \(e=1\), and \(q=L_{2^j}\) is prime for some \(j\ge2\), with
\[
 Y=(q^2+1)/5,\qquad
 \{a,c\}=\{F_{2^j-1},F_{2^j+1}\}.
\]
Conversely every such Lucas prime gives a successful row in the prescribed full-prefix class. In particular \(q=2207=L_{16}\) gives row 974170, with pair (610,1597), after the examples q=7 and q=47. The theorem does not assert infinitely many such primes or solve Erdős–Straus.

## The divisibility descent

More generally suppose \(m\ge4\), \(s,Q,r>0\), \(\gcd(a,c)=1\), and
\[
 mr\,ac=sQ^2+1,\qquad sQ\mid a+c.
\]
Write \(a+c=s j Q\) and \(C=s j^2\). Eliminating Q gives
\[
 a^2+c^2+C=(mrC-2)ac. \tag{1}
\]
Set \(K=mrC-2\). For an ordered pair \(a\le c\), Vieta mutation replaces c by \(c'=Ka-c=(a^2+C)/c\), a positive integer preserving the equation and coprimality. If \(c^2>a^2+C\), this strictly decreases the sum of the pair. Iterating and reordering terminates at a reduced pair with \(c^2\le a^2+C\). We need preserve only equation (1), not the original named value of Q, during descent.

At this reduced pair
\[
 mr=\frac{a^2+c^2+2ac+C}{Cac}
 \le \frac{2}{C}+\frac{2a}{Cc}+\frac{2}{ac}
 < \frac4C+\frac2{a^2}.
\]
The strict final inequality follows because if c>a the denominator comparisons are strict; if c=a the first upper estimate is strict since C>0. If \(C\ge2\), this gives \(mr<4\), impossible. Therefore \(C=s=j=1\). The reduced condition \(c^2\le a^2+1\) now forces \(a=c\), hence \(a=c=1\). Equation (1) gives \(mr=5\), so \(m=5,r=1\). In the original pair, not just the seed, \(ac=Y\) and \(a+c=Q\).

The descent is reversible. With \(K=3,C=1\), the only ascending ordered step from \(a\le c\) replaces the smaller by \(3c-a\); from (1,1) both choices coincide up to exchange. Thus all sorted pairs are \((F_{2i-1},F_{2i+1})\) for \(i\ge0\), with \(F_{-1}=F_1=1\). Their sums are \(L_{2i}\).

## From a fresh power to the descent, and sufficiency

Write \(D=s q^{2e}=sQ^2\). Since \(q^{2e}\) is fresh, s is the least positive multiplier giving the residue \(-1\bmod m\), hence \(s<m\). Also \((q,m)=(s,m)=1\), and \(q\nmid s\). A multiple of s and a multiple of Q separately occur earlier: choose their first multipliers in the residue class, each less than m, and use \(Q>m\) to see both resulting products are less than \(sQ^2\). Therefore \(sQ\mid g\). Apply the descent with \(r=Y/(ac)\). It forces \(m=5,s=1,a+c=q^e\).

If \(e\ge2\) and \(q\ge7\), already \(q^{2e-1}\mid g\) (again take the first multiplier, less than 5), contradicting \(a+c=q^e\). For \(q=3,e=2\), the earlier modulus \(2\cdot3^3<3^4\) supplies the same contradiction; for \(q=3,e\ge3\), an earlier multiple of \(3^{2e-2}\) with multiplier at most 4 suffices. For \(q=2\), every even-index Lucas number which is even is 2 mod 4 (the recurrence mod 4 has period 6), so no \(2^e\) with \(e\ge2\) is possible. The condition \(Q>5\) and \(q\nmid5\) completes the exponent argument.

Now a prime \(q=L_{2i}>5\) requires \(2i\) a power of two: if \(2i=d k\) with k>1 odd, then \(L_d\) divides \(L_{dk}\) by the odd power-sum identity, with \(1<L_d<L_{dk}\). Conversely let \(q=L_{2^j}>5\) be prime and j≥2. The Fibonacci pair from (1) gives \(5ac=q^2+1\), so \(q^2\equiv-1\bmod5\). Thus \(q^2\) is itself the first multiple of \(q^2\) in the row progression and is fresh. The overlap with the earlier moduli is exactly q, since a smaller q-multiple does occur. The pair sums to q, meets the criterion, and gives infinitely many prime p in the compatible CRT progression by [Dirichlet's theorem as used in the terminal criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md). This infinitude is in p for a fixed successful row, not in distinct q.

In combination with the earlier fresh-exponent bound, this closes the square-power branch in the classification of sufficiently large terminal rows for each fixed m. The general exponent-one cofactor tests remain distinct.

## Exact replay

The replay enumerates the arithmetic antecedent for \(4\le m\le34\), \(1\le s\le m\), \(1\le Q\le180\), and checks the next prime-square example. This is not used for the proof.

```js
// Exact finite consistency check and Lucas reconstruction.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let hits=[];
for(let m=4;m<=34;m++)for(let s=1;s<=m;s++)for(let Q=1;Q<=180;Q++){
  const D=s*Q*Q;if((D+1)%m)continue;
  const Y=(D+1)/m, div=[];
  for(let a=1;a*a<=Y;a++)if(Y%a===0){div.push(a);if(a*a<Y)div.push(Y/a);}
  for(const a of div)for(const c of div)if(a<=c&&Y%(a*c)===0&&gcd(a,c)===1&&(a+c)%(s*Q)===0){
    if(s!==1||m!==5||a*c!==Y||a+c!==Q)throw Error([m,s,Q,a,c]);
    let [u,v]=[a,c];while(u!==v)[u,v]=[3*u-v,u];if(u!==1)throw Error("orbit");
    hits.push([Q,Y,a,c]);
  }
}
function prime(n){for(let l=2;l*l<=n;l++)if(n%l===0)return false;return n>1;}
if(!prime(2207)||610*1597!==974170||610+1597!==2207)throw Error("third witness");
console.log(hits, "and the next marked prime is 2207.");

```
