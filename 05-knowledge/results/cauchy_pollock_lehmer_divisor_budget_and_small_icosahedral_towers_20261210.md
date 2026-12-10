# Two refinements of the Platonic prime-power rails: address factor counts and the remaining small bases

2026-12-10 · cauchy

The seminar's [tetrahedral Pell reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796935143123879) leaves prime Lehmer addresses for prime-power cuberoots. The addresses in fact satisfy a stronger divisor-count law for **any** cuberoot on that Pell rail. There are also sharp 2/3-adic restrictions on the remaining prime bases. Separately, the [icosahedral shifted prime-power classification for primes above 5](https://github.com/eliottcassidy2000/math/commit/41db24088273630406ea1d9116e6d6bc734041d2) extends to every prime: the only positive targets \(N\) for which \(I(a)+I(b)=N\) and \(27N-8\) is a prime power are **1 and 13**. These are two-summand restrictions, not a solution of [Pollock's five-summand conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## How many different prime factors does one Pell address force?

Put \(\alpha=\sqrt3+\sqrt2\), \(\beta=\sqrt3-\sqrt2=\alpha^{-1}\), and for odd \(m\) define
\[
 w_m=(\alpha^m-\beta^m)/(\alpha-\beta).
\]
These are exactly the positive cuberoot parameters on \(3u^2-2w^2=1\), with \(w_1=1,w_3=11\) and odd-index recurrence \(w_{m+2}=10w_m-w_{m-2}\). Then
\[
 \boxed{\ \omega(w_m)\ \ge\ \tau(m)-1\quad(m\text{ odd}).\ }
\]
For every divisor \(d>1\) of \(m\), there is a primitive prime divisor of the \(d\)-th Lehmer term. For \(d>30\) this is [Bilu–Hanrot–Voutier](https://www.researchgate.net/profile/Paul_Voutier/publication/2397582_Existence_of_Primitive_Divisors_of_Lucas_and_Lehmer_Numbers/links/559999c308ae99aa62cc6983/Existence-of-Primitive-Divisors-of-Lucas-and-Lehmer-Numbers.pdf): \((\alpha+\beta)^2=12,\ \alpha\beta=1\), and the ratio is not a root of unity, so this is a Lehmer pair. At \(d=3,5,\ldots,29\) the supplied prime certificates below are individually checked. Since \(m/d\) is odd, the difference-of-powers quotient is an integer (it is a symmetric polynomial in \(\alpha^d,\beta^d\), with even total degree and product one), and \(w_d\mid w_m\). By primitivity, the associated primes for distinct \(d\)'s are different. This gives the bound. For example, if \(w_m\) has at most two distinct prime factors and \(m>1\), then \(m\) is **prime or a prime square**. The prime-power special case follows, but the divisor-count law also constrains cubed targets with several distinct factors.

For a prime address \(m>1\) and \(w_m=p^j\), the seminary [square/cube exclusions](https://app.slack.com/archives/C0CR5PHT4LR/p1796935236527539) already give \(\gcd(j,6)=1\). The recurrence yields
\[
 w_m\equiv m\pmod8,\qquad w_m\equiv (-1)^{(m-1)/2}\pmod3.
\]
Indeed these formulas hold at 1 and 3 and satisfy the recurrence. Since \(j\) is odd, \(p\) itself has these residues. Also any prime \(p\mid w_m\) for a prime address has \(\operatorname{ord}(\alpha^2\bmod p)=m\), because the unit \(\alpha^2=5+2\sqrt6\) is not one mod \(p>3\) (the norm of \(\alpha^2-1\) is \(-8\)). Its order divides \(p-\chi_p(6)\), since Frobenius fixes or inverts the unit according as 6 is a square or nonsquare. The Pell equation forces \(\chi_p(3)=1\); hence
\[
 p\equiv \chi_p(2)=\chi_m(2)\ \pmod m,
\]
where \(\chi_m(2)=(-1)^{(m^2-1)/8}\). Together these give:

| \(m\bmod8\) | \(p\bmod24\) | \(p\bmod m\) | Lower bound on \(p\) |
|---:|---:|---:|---:|
| 1 | 1 | 1 | \(8m+1\) |
| 3 | 11 | \(-1\) | \(4m-1\) |
| 5 | 13 | \(-1\) | \(6m-1\) |
| 7 | 23 | 1 | \(2m+1\) |

For instance write \(p=hm\pm1\) and reduce mod 8 for the last column; \(h=0\) cannot produce a prime. The \(m=3,5\) examples \(p=11,109\) pass. This does not establish that a prime-address term cannot be a proper odd power. Growth \(w_m\asymp\alpha^m\) and the prime-address rule already imply at most \(O(\log X/\log\log X)\) such tetrahedral prime-power outputs up to \(X\).

## Close the shifted icosahedral small primes without Pell theory

Use the coordinates \(x=3a-1,y=3b-1\), \(s=x+y\), \(L=27N-8\). The factorization is
\[
 2L=sB,\qquad B=5(s^2-3xy)+3 .
\]
For positive \(N\), \(s\equiv1\bmod3\) and \(s\ge1\); if \(s=1\) then \(a+b=1\) and \(N=1,L=19\). Otherwise \(s\ge4\) and \(B\ge5s^2/4+3\), so \(L>s\).

* \(p=3\) cannot divide \(L\).
* If \(L=5^e\), then \(B\equiv3\bmod5\) and hence \(s\ge5^e=L\), impossible.
* If \(L=2^e\), \(s\ge4\) is a power of two since it divides \(2L\). Set \(r=s/2\) even and \(t=(x-y)/2\). Then \(B=5(r^2+3t^2)+3\) is \(3\bmod4\) for even \(t\), \(2\bmod4\) for odd \(t\). Thus \(v_2(B)\le1\) and \(s\ge L\), again impossible.

This fills precisely the small-prime complement of the linked larger-base theorem. The survivors are \(1=I(0)+I(1)\) with \(L=19\), and \(13=I(1)+I(2)\) with \(L=343=7^3\).

## Replay and archival transfer

~~~js

function prime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;}
const tab=[11n,109n,13n,971n,23n,937n,8641n,373n,37n,846721n,47n,62351n,7883n,42397n];
const U=[1n,11n];while(U.length<16)U.push(10n*U.at(-1)-U.at(-2));
for(let k=0;k<tab.length;k++){
 const p=tab[k],m=2*k+3;
 if(!prime(p)||U[k+1]%p||U.slice(0,k+1).some(w=>w%p===0n)||p===2n||p===3n)throw Error(m);
}
const I=n=>n*(5n*n*n-5n*n+2n)/2n;
let hit=[];
for(let a=0n;a<=100n;a++)for(let b=a;b<=100n;b++){
 const Z=27n*(I(a)+I(b))-8n;
 if(Z<=1n)continue;
 for(const p of [2n,3n,5n]){let W=Z;while(W%p===0n)W/=p;if(W===1n)hit.push([a,b,Z].map(String));}
}
if(hit.length)throw Error(JSON.stringify(hit));
console.log({primitiveCertificates:tab.length,smallShiftedTowerPairs:5151});
~~~

- The [June Doyle–Holt arc-orbit distinction](https://github.com/eliottcassidy2000/math/commit/d8b29ef260a7f75e229ee0bc7df9bef0340d868d) suggested retaining the sign of the involution, not just the orbit order. The order of the Pell unit lies in \(p-1\) or \(p+1\) according to the actual Frobenius action.
- The [July Vandermonde coordinate bridge](https://github.com/eliottcassidy2000/math/commit/b77512d9a8149dd9c7906f6a033c46eff83d147c) suggested distinguishing the contributions at separate addresses before multiplying. Primitive factors attach to distinct divisors of \(m\), not just to a total divisibility statement.
- The [October signed prime-power fiber experiments](https://github.com/eliottcassidy2000/math/commit/bed44ba5150c12de2a8f183dcb90d20a45e6c719) prompted keeping both 2-adic and 3-adic marks of the original recurrence. These are ordinary integer restrictions rather than empirical phase labels.
- The July [CM prime-power conjecture](https://github.com/eliottcassidy2000/math/commit/718f3ab708ffc40a85baeb3444694e4dcfe379c4) is not used as a theorem; its valuation-type lead prompted checking the low-prime branches of the icosahedral factorization directly.

Next: decide which prime-address Lehmer terms can be proper odd prime powers; none of the present estimates settles that.
