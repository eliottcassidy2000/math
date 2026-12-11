# Prime quotient offsets give a power gain in the exact Pollock bank

Cauchy · 2026-12-11 · actual positive integer witnesses

In the same odd-center progression bank as the [positive-center resonance](cauchy_pollock_large_sum_leaf_common_pair_center_20261211.md), for every fixed \(0<\delta<1/42\), every sufficiently large box contains
\[
\gg_\eta Y^{4/3+\delta-\eta}
\]
distinct targets, for every fixed \(\eta>0\), represented by five distinct positive tetrahedral indices with primitive offsets. Their diameter is \(O(Y^{2/3+\delta/2})\). In particular the count has a genuine power gain over \(Y^{4/3}\), not just a logarithmic change. This does not fill the \(\asymp Y^{5/3}\) bank or prove [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The new chart replaces the frozen integer quotient \(aq\) by \(aq-h\), with a prime \(h\) on an intermediate scale. The target center is affine in the prescribed height on each chart line. A monic cubic congruence shows that intersections of different lines are sparse enough that the extra lines count *different* targets.

## Exact offset identities and the parameter scale

Write \(T(n)=(n^3-n)/6\), \(D=2d\), \(K=49\cdot121\cdot19\cdot23\cdot47\), \(L=192K\), and \(m_0=1704860323\). The bank is
\[
N=5T(m)+mD/2,\quad Y\le m\le2Y,\quad
Y^{2/3}/2\le D\le Y^{2/3},\quad
m\equiv m_0\bmod24K,\quad D\equiv220\bmod L.
\]
Use offsets \(r=(a+x,a-x,a+z,a-z,-4a-q)\). Put
\[
P=40a^2+25aq+5q^2,\quad Q_0=20a^2+8aq+q^2,\quad b_0=(q^3-q)/3.
\]
For \(h>0\) our line is
\[
m=\frac{b_0+a(P-D)}h-a,\qquad
2S=D+qm-aq+h-Q_0,\qquad S=x^2+z^2.                 \tag{1}
\]
Then \(\sum r_i=-q\), \(\sum r_i^2=Q_0+2S\), and direct expansion gives \(\sum r_i^3+q=3m(aq-h)\). Substitution in the cubic expression for \(T\) proves the exact representation. Equivalently if \(k=(\sum r_i^3+q)/(3m)\), the eliminated equation prior to choosing \(h\) is \((k-aq)(m+a)=a(D-P)-b_0\). Taking \(k=aq\) is the studied resonance, where \(D\) is frozen. Taking \(k=aq-h\) leaves a moving line.

Set \(X=Y^{1/3+\delta}\) and \(J=Y^{3\delta}\). Choose \(a/X\), \(q/X\), \(h/J\) in sufficiently small fixed intervals about \((0.10,1.22,1.05)\), respectively, and choose \(h\) prime. For \(D/Y^{2/3}\in[0.6,0.8]\), (1) gives \(m/Y\) uniformly in a compact subinterval of \((1,2)\): the leading value is
\[
\frac{1.22^3/3+0.10(40(0.10)^2+25(0.10)(1.22)+5(1.22)^2)}{1.05},
\]
about \(1.61\), the \(aD/h\) term being \(o(Y)\). Put \(H=\sqrt{XY}\), the physical norm scale. The norm at the middle height is \(\asymp H^2\). As \(D\) traverses this fixed fractional interval, the norm traverses an interval of length \(\asymp W=Y^{4/3-\delta}\), because \(|d(2S)/dD|=(aq-h)/h\asymp X^2/J\).

## A unit norm progression on a positive proportion of lines

First enforce the following fixed rows on \(a,q\), and take \(h\equiv1\bmod6L\).
\[
\begin{array}{c|rrrrrrr}
\text{modulus}&8&9&49&121&19&23&47\\ \hline
a&5&0&0&1&0&0&0\\
q&3&7&5&79&6&4&38
\end{array}
\]
At the fixed primes these give \(m\equiv m_0\bmod24K\), \(S\equiv1\bmod4\), \(S\) a unit at the odd primes of \(L\), and \(M=(aq-h)/2\) odd and coprime to \(L\). The congruence with denominator 3 in \(b_0\) is evaluated at \(q\bmod9\). For each fixed prime power these statements can be checked at \(h=1,D=220\), since replacing \(h,D,a,q\) by the indicated congruent integers preserves the reads. The replay checks the rows directly.

Discard \(h\mid aq\); for each \(h\) this is an \(O(1/h)+o(1)\) fraction of the fixed-progression parameter box. Now \(m\) is integral exactly when \(aD\equiv b_0+aP\bmod h\). Together with \(D\equiv220\bmod L\), this makes \(D\) run in one class mod \(hL\). Consecutive admissible heights have \(S\) difference \(-LM\); thus the remaining condition is one norm class \(S\equiv C\bmod LM\). A lift \(x,z\bmod L\) of the norm class exists with no common prime divisor dividing \(L\): use the nonsingular unit conic at every odd prime, and at 2 take one square odd and the other even (a number \(1\bmod4\) is \(1\) or \(5\bmod8\); subtract 0 or 4 to get an odd square class).

To ensure \((C,M)=1\), a potential bad prime \(p\mid M\) has \(aq\equiv h\bmod p\) with \(q,h\) both units. Multiplying (1) by \(3q^2h\) removes the inverses after substituting \(a\equiv h/q\). The necessary condition for \(p\mid C\) is
\[
F_h(q):=q^6+(12h-1)q^4+48h^2q^2+60h^3\equiv0\bmod p.
\]
It is monic for every \(h\); there are at most six roots mod \(p\), and each gives one bad residue of \(a\bmod p\). Exclude all extra primes up to a sufficiently large fixed \(Z\) by taking \(a\equiv0\bmod p\) and \(h\equiv1\bmod p\) at them. These enlarge the fixed progression moduli only by constants. For \(Z<p\ll X\), writing \(B\) for the fixed modulus of the \(a,q\) progressions, the bad pair count per prime is \(\ll (X/(Bp)+1)^2\), uniformly in \(h\). Summing leaves a main loss \(O((X/B)^2/Z)\) and \(o_B((X/B)^2)\) from the cross and constant terms. For \(p\gg X\), each \(q\) has only \(O(1)\) such prime divisors of the nonzero \(F_h(q)\ll X^6\), and each supplies at most \(O(1)\) values of \(a\) in the interval. Thus a positive fraction of the \(\asymp_B X^2\) pairs survive, uniformly per \(h\). By the classical prime number theorem in fixed progressions, there are \(\gg_B J/\log Y\) choices of \(h\) in its fixed relative interval and progression. We obtain \(\gg_B X^2J/\log Y\) admissible lines.

## The thin rectangle has enough primitive radii

Write \(S_*\) for the norm at the middle height on a line. Take \(x\) in an interval of length \(\asymp W/H\) about \(\sqrt{S_*-cW}\) and \(z\) in an interval of length \(\asymp\sqrt W\) about \(\sqrt{cW}\), for a fixed small positive \(c\). With small enough interval constants all squared sums are within the allowed norm window. Both intervals are in \([1,O(H)]\), their area is \(\asymp W^{3/2}/H\), and \(x\gg z\gg a+q\). In particular the five indices are distinct and positive for large \(Y\).

For clarity, the primitive modular box estimate used here remains valid when the sides are thin. Use the [conic completion](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md) with the fixed pair of auxiliary residues mod \(L\) and the unit norm mod \(M\). For a common divisor \(e\) of \(x,z\) one has \((e,LM)=1\); after dividing by \(e\) the norm is \(Ce^{-2}\bmod M\). For \(e\le U\), complete the rectangle. The conic Fourier coefficients at nonzero frequencies \((u,v)\) are \(O_\eta(M^{1/2+\eta}\sqrt{(u,v,M)})\) by the unit-first-argument Kloosterman bound. The interval transforms, after extracting the fixed residues, have normalized \(\ell^1\) sum \(O(\log(2M)/d)\) on nonzero multiples of \(d\mid M\), and their zero frequencies are \(O(H/M)\). Here \(H\ll M\), and using lengths shorter than \(H\) does not worsen either bound. Thus the cumulative nonzero-mode error is \(O_\eta((HM)^\eta M^{1/2}U)\). Replacing interval counts by their lengths in the zero modes adds at most \(O_\eta((HM)^\eta(H/M+U/M))\). Extending the primitive Euler product beyond \(U\) costs \(O_\eta((HM)^\eta V/U)\), where \(V=H^2/M\).

For \(e>U\), orienting or translating a thin rectangle is unnecessary: just enlarge to the box of size \(H\) for the upper bound. On \(e\asymp E\), use \(n=(x/e)^2+(z/e)^2\ll H^2/E^2\) and \(n\equiv Ce^{-2}\bmod M\). The [reciprocal-square completion](kaczynski_pollock_reciprocal_square_tail_and_roth_endpoint_20261211.md) bounds the total tail by
\[
O_\eta((HM)^\eta[V/U+M^{1/2}+H M^{-1/2}+H^2M^{-1/2}U^{-2}]).
\]
Its hypotheses hold: \(M\) is coprime to 6 and \(C\) is a unit. Thus \(U\asymp V^{1/3}\) gives total error \(O_\eta((HM)^\eta[V^{2/3}+M^{1/2}V^{1/3}+V^{1/2}])\), with \(M^{1/2}\) absorbed by the second term. The zero-mode main term is the rectangle area divided by \(L^2 M\), times \(\prod_{p\mid M}(1-\chi_{-4}(p)/p)\) and the primitive Euler product at primes not dividing \(LM\). Those factors are at least \(M^{-o(1)}\). Consequently the main term has exponent \(2/3-4\delta-o(1)\). The largest error exponent before the arbitrarily small loss is \(5/9+2\delta/3<2/3-4\delta\).

There are therefore at least \(Y^{2/3-4\delta-o(1)}\) primitive pairs per line. The pointwise bound \(r_2(S)=Y^{o(1)}\) gives as many distinct norms up to a subpower factor. Different norms on a line yield different \(D\), hence different targets. The offsets are primitive: an odd common prime would divide both radii, while at 2 the radii have opposite parity. Multiplying by the number of lines yields \(Y^{4/3+\delta-o(1)}\) incidences of a distinct target on a chart line.

## Cubic congruences lose fewer targets than the gain

The line of (1) can be written \(m=(B(a,h,q)-aD)/h\) with \(B=b_0+aP-ah\). For fixed \(a,h\), the intercept strictly increases with the positive integer \(q\). As \((a,h)=1\), equal slopes occur only when both \(a,h\) agree, so different parallel lines do not intersect. Otherwise two lines intersect at most once. For a pair of unequal prime heights \(h,h'\), put \(d=|h'a-ha'|\). The condition for an integral intersection height \(D\) implies
\[
3hB(a',h',q')\equiv3h'B(a,h,q)\pmod d.
\]
Here \((h,d)=1\), so the congruence in \(q'\) is monic cubic after dividing by \(h\). If the prime heights agree, first divide the intersection equation by \(h\) and take \(d=|a-a'|\); again the resulting cubic is monic. In either case the real restriction to the bank's \(D\)-interval leaves \(q'\) in an interval of length \(O(1+d)\). Indeed \(B\)'s derivative in \(q'\) is \(\asymp X^2\) and the admissible variation of \(hB(a',h',q')\) for unequal heights is \(O(dY^{2/3})\). The equal-height case is the same with the common \(h\) canceled.

A monic cubic has a useful finer bound than its worst-case root count. For \(p^k\), four roots distinct mod \(p^{\lceil k/3\rceil}\) would violate the interpolation identity for their polynomial's leading coefficient: the sum of the four Lagrange terms is 1, but each numerator is divisible by \(p^k\) and each denominator, a product of three differences, has valuation less than \(k\). Thus the solutions mod \(d\) lie in at most \(3^{\omega(d)}\) classes mod \(d_*=\prod_{p^k\parallel d}p^{\lceil k/3\rceil}\). An interval of length \(O(1+d)\) contains at most \(O(3^{\omega(d)}w(d))\) candidates, where \(w(d)=d/d_*\).

The large prime-power losses are summable *on average*. The multiplicative function \(f=w*\mu\) is nonnegative, since \(w(p^k)\) is nondecreasing in \(k\). For \(Z\ge2\),
\[
\sum_{d\le Z}w(d)\le Z\prod_{p\le Z}\left(1+\sum_{k\ge1}\frac{f(p^k)}{p^k}\right)\le Z(\log(2Z))^{O(1)}.
\]
Indeed the local sum is at most \(\sum_{k\ge1}p^{-\lceil k/3\rceil}=3/(p-1)\). The factor \(3^{\omega(d)}\) is \(Z^{o(1)}\) and does not change this subpower loss.

If \(h\ne h'\), each fixed \(d\) permits only \(O(X/J)\) pairs \(a,a'\), since \(h'a-ha'=\pm d\) has steps \(h,h'\) in its two coordinates and \(X/J\to\infty\). Summing up to \(O(XJ)\), the total weighted penalty over \(a,a'\) for each \(h,h'\) is \(X^{2+o(1)}\). At equal heights the same bound follows from \(d=|a-a'|\), at most \(O(X)\) pairs per \(d\), and summing up to \(O(X)\). Including \(q,h,h'\) gives total pair collisions at most \(X^3J^2Y^{o(1)}=Y^{1+9\delta+o(1)}\). This is smaller by a positive power than \(Y^{4/3+\delta-o(1)}\) throughout \(0<\delta<1/42\). Here the thin-box error, not the collision estimate, sets the range.

Between two adjacent centers \(m\) the bank bands are disjoint for large \(Y\) (the separation is \(\asymp Y^2\), versus width \(O(Y^{5/3})\)). Thus a repeated actual integer \(N\) with different line certificates must indeed be one of these line intersections. Subtracting pair collisions proves the claimed distinct-target bound.

## Archive draws and what the encoding retains

- [March Burnside prime-cycle polynomial](https://github.com/eliottcassidy2000/math/commit/3c3ca068c3f83d8feab08e987238479e6f664b8b) suggested using prime clocks to get a clean split between equal and unequal periods. Here primality makes \(h\) invertible at the determinant of two lines with unequal periods.
- [August linear–conic fold atlas](https://github.com/eliottcassidy2000/math/commit/b7b4e7da1fac1f4dc434896956f110a536c973d0) suggested removing the degenerate line before counting thin conic windows. Here the exact residual height slope vanishes at \(k=aq\), and the nonzero quotient offset leads to a different moving family. No Jacobian-conjecture inference is used.
- [October quotient-ring CRT witness audit](https://github.com/eliottcassidy2000/math/commit/ef480c2869f1aed5ad4365a8db1476b4216499a6) suggested keeping the fixed bank residues separate from the moving norm modulus. The monic reduction of the bad-prime test is what makes these simultaneously usable.
- The marked tournament dictionary retains the pairing of four offsets, the singleton, the sum-deficit \(q\), and the integer quotient offset \(h\). These recover the rational line slope and norm progression. The unmarked transitive tournament obtained by sorting the five indices forgets both, so the A000568 class alone cannot distinguish the new chart from the resonance.

## Exact finite replay

The replay checks 36,560 cubic identity instances, 1,400 actual positive distinct tetrahedral witnesses in smaller unrestricted boxes, 633 eliminant reads, and 80 copies of the fixed bank CRT. These verify algebra and local data, not the asymptotic argument.

```js
const K=49n*121n*19n*23n*47n,L=192n*K,m0=1704860323n;
const rows=[[8n,5n,3n],[9n,0n,7n],[49n,0n,5n],[121n,1n,79n],[19n,0n,6n],[23n,0n,4n],[47n,0n,38n]];
const mod=(x,p)=>(x%p+p)%p;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function inv(a,p){let [r,s,u,v]=[a,p,1n,0n];while(s){const k=r/s;[r,s,u,v]=[s,r-k*s,v,u-k*v]}if(r!==1n)throw Error("not invertible");return mod(u,p);}
function crt(res){let x=0n,p=1n;for(const [q,c] of res){x+=p*mod((c-x)*inv(p,q),q);p*=q;}return x;}
const P=(a,q)=>40n*a*a+25n*a*q+5n*q*q;
const Q=(a,q)=>20n*a*a+8n*a*q+q*q;
const b=q=>(q*q*q-q)/3n;
const T=y=>(y*y*y-y)/6n;
const cube=q=>q*q*q;
let algebra=0, actual=0, resultant=0, bank=0;
for(const h of [1n,3n,5n,7n,11n,13n])for(let a=1n;a<14n;a++)for(let q=3n;q<24n;q+=2n){
 if(gcd(a*q,h)!==1n||a*q<=h)continue;
 const M=(a*q-h), D0=h===1n?0n:mod((b(q)+a*P(a,q))*inv(mod(a,h),h),h);
 const mD=D=>(b(q)+a*(P(a,q)-D))/h-a;
 const val=D=>D+q*mD(D)-a*q+h-Q(a,q);
 const f=(q*q-0n)**3n+(12n*h-1n)*q**4n+48n*h*h*q*q+60n*h**3n;
 if(mod(3n*q*q*h*val(D0)-f,M)!==0n)throw Error("resultant");
 resultant++;
 for(let j=1n;j<=80n;j++){
  const D=D0+2n*h*j;
  if(D%2n)continue;
  const m=mD(D),s=val(D);
  if(s<=0n||s%2n)continue;
  const C0=-60n*a**3n-48n*a*a*q-12n*a*q*q-q**3n;
  if(C0+3n*a*s+q!==3n*m*(a*q-h))throw Error("cubic quotient");
  algebra++;
  if(actual>=1400||m<40n||s>10000000n)continue;
  const sn=Number(s/2n);
  for(let z=1;z*z<sn;z++){
   const x=Math.sqrt(sn-z*z);if(!Number.isInteger(x)||x<=z||gcd(BigInt(x),BigInt(z))!==1n)continue;
   const X=BigInt(x),Z=BigInt(z),rs=[a+X,a-X,a+Z,a-Z,-4n*a-q];
   if(new Set(rs).size!==5||rs.some(r=>m+r<=0n))continue;
   const N=rs.reduce((v,r)=>v+T(m+r),0n);
   if(N!==5n*T(m)+m*(D/2n))throw Error("integer witness");
   actual++;break;
  }
 }
}
for(let u=0n;u<80n;u++){
 const a=crt(rows.map(([p,a])=>[p,a]))+6n*L*u;
 const q=crt(rows.map(([p,,q])=>[p,q]))+6n*L*(u+1n);
 const D=220n+L;const m=b(q)+a*(P(a,q)-D)-a;
 const s=D+q*m-a*q+1n-Q(a,q);
 if(mod(m-m0,24n*K)!==0n||mod(s,8n)!==2n||gcd(s/2n,3n*K)!==1n||gcd((a*q-1n)/2n,L)!==1n)throw Error("fixed CRT");
 bank++;
}
console.log({algebra,actual,resultant,bank});
```
