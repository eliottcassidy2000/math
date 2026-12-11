# Erdős #25: recurrent core tails and two pervasive prime colours

**PROVED, restricted logarithmic-density criterion.** For certain common profinite shifts, the residues at *both* colours of primes may disagree with a rational approximation on sets of divergent reciprocal sum. Instead of charging the full tail of the private tags, it suffices to cover its recurrent core support almost everywhere. There is a genuinely mixed example with no natural density. General [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## Tail lemma

Partition the original rules into countably many families indexed by \(j\). For each family fix a periodic private test \(H_j\) (a finite union of congruence classes), so each prescribed row cylinder in that family is exactly
\[
  H_j\cap\{d_i\mid n\}.
\]
The physical row must still be a single residue class; activation can be at any prescribed finite \(T_i\ge m_i\). Here \(d_i\) is a core divisor, and no coprimality between core divisors is required. Work on \(\widehat{\mathbb Z}\), writing \(U\) for the unactivated full union, \(M(D)=\bigcup_{d\in D}\{d\mid n\}\), \(C_j=M(\{d_i:i\text{ in family }j\})\), and
\[
  L_J=\bigcup_{j>J}C_j,\qquad L_\infty=\bigcap_J L_J.
\]
The same symbols denote restrictions to the positive integers when counting. If \(\mu(L_\infty\setminus U)=0\), the activated union has logarithmic density \(\mu(U)\) and is approximable by finite original rows in upper logarithmic density. More precisely the limit of the upper logarithmic errors of finite original prefixes is at most \(\mu(L_\infty\setminus U)\).

To prove it, use the [Davenport–Erdős theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf): a union of multiples is approximable by finite original divisibility gates in upper logarithmic density, since its logarithmic density is the limit of the finite union densities. Consequently its intersection or difference with a fixed periodic set has logarithmic density equal to the corresponding Haar measure (use periodicity on the finite approximation, and bound the omitted error by the unconditioned error). For every fixed \(J\), approximate all the families \(j\le J\) with finite original witnesses, to arbitrary total error. Indeed the witnesses eventually activate, and the remaining integer hits from a family lie in the tail of its core multiples union outside the finite core approximation. The private test \(H_j\) can only decrease that error. Add any other finite original list to the approximation, and let \(F\) be its entire unactivated support together with that of the witnesses already chosen. All original hits in \(F\) are included eventually. Additional hits from \(j>J\) lie in \(L_J\setminus F\), whose logarithmic density equals its Haar width by Davenport–Erdős because \(L_J\) is again a union of multiples. Send the approximation width of \(F\) up to \(\mu(U)\) at fixed \(J\) and then let \(J\to\infty\). Continuity from above gives the error bound. The lower bound comes from finite original rows. The same proof works with core gates \(d_i\mid vn-C\) for a single fixed integer affine background \(vn-C\), \(v>0\), by the standard affine harmonic pullback used in the [first-disagreement theorem](erdos25_profinite_first_disagreement_log_density_erdos_20261211.md).

## Prime tags and two colours

Let \(\mathcal A,\mathcal B\) be a partition of primes. Allow any core divisor supported on \(\mathcal A\), and a private tag \(p\in\mathcal B\) with one fixed mark modulo \(p\). At a core address \(x\), the probability of missing all tags is the CRT product over tags whose \(C_p\) contain \(x\). Thus the tail lemma applies whenever, for almost every \(x\) in infinitely many \(C_p\), the sum \(\sum_{p:x\in C_p}1/p\) diverges. This is not a requirement that every core have a tag of its own, or that different core supports be disjoint. For instance, if \(\sum_{p\in\mathcal B}1/p=\infty\) and the \(C_p\) are decreasing along the tags, recurrent points lie in every \(C_p\) and the condition holds. Equal supports \(C_p=M(D)\) are an especially useful case: arbitrary phases on the tags and finite activation delays then give logarithmic density \(\mu(M(D))\). The proof of this equal-support case also works if each fixed core \(d\) individually has a divergent reciprocal supply of distinct prime tags not dividing \(d\), without any global partition of the prime sets.

## A two-colour log-only example

We construct disjoint prime sets \(\mathcal A,\mathcal B\) of divergent reciprocal weight each, with \(2,3\in\mathcal B\), and cores \(D\) supported on \(\mathcal A\), so that rules \(m=dp\), \(d\in D,p\in\mathcal B\), are all restrictions of one common profinite shift: \(\beta_p=0\) on \(\mathcal A\), and \(\beta_p=1\) on \(\mathcal B\). Activate at \(m\). Unique factorization gives just one row per modulus.

At stage \(j\), the current \(\mathcal B_j\) is finite and contains \(2,3\). Set
\[
  y=N\exp(-\sqrt{\log N})/2 .
\]
Choose \(N=N_j\) large enough that the Haar width of the multiples of every integer in \((y,2N]\) is less than \(2^{-j}/100\). This is possible by Erdős's divisor-interval limit as stated in [Ford, §1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf): \(2N=y^{1+u}\) here with \(u\to0\). Also choose \(y\) larger than every previously chosen core and \(N\) larger than all primes already allocated. Later \(\mathcal B\)-primes are chosen above \(2N\). After this stage, reserve an unallocated finite block of primes above \(2N\) for \(\mathcal A\) of reciprocal weight at least 1; then add another disjoint finite block of reciprocal weight at least 1 to \(\mathcal B\). This gives the two divergent sums. Put every unallocated prime into \(\mathcal A\) at the end.

For each \(n\in(N,2N]\) with \(n\equiv3\bmod6\), take its \(\mathcal A\)-part \(d\) whenever \(d>y\), and include it in \(D\). The logarithm of the discarded \(\mathcal B\)-part has sum over \(n\le2N\) at most \(2N\sum_{p\in\mathcal B_j}\log(p)/(p-1)\). This follows from summing \(\lfloor 2N/p^k\rfloor\) over \(k\ge1\); no later \(\mathcal B\)-prime can divide these \(n\). If \(d\le y\), the discarded log exceeds \(\sqrt{\log N}\). Since \(\mathcal B_j\) is finite when \(N\) is selected, make \(N\) large enough that at most \(N/12\) such exceptions occur. There are \(N/6+O(1)\) eligible odd multiples of 3 to begin with. For each retained one, \(3\mid n/d\), so \(n\ge3d>2d\) and \(n\) hits the rule with \(p=2\). Hence the upper natural density of the activated union is at least \(1/24\). Its logarithmic density, by core saturation and the tail lemma, equals \(\mu(M(D))\le\sum_j2^{-j}/100=1/100\). Therefore natural density fails.

The first-disagreement cost from the preceding theorem is infinite for *every* rational background \(C/v\). On each prime colour the background agrees at the first digit only at primes dividing \(C\) or \(C-v\), respectively, apart from the finite denominator primes. At least one of those two integers is nonzero, and each colour has divergent reciprocal weight. Nor do finitely many rational congruence patterns \(v_s a_i\equiv C_s\bmod m_i\) suffice: for any given core \(d\), one of the finitely many patterns would have to work for infinitely many \(p\in\mathcal B\), forcing \(C_s=v_s\) from the private mark and then \(d\mid v_s\) from the core. This cannot hold for arbitrarily large \(d\).

## Gap

Pointwise recurrence is not the same as divergent tag weight. Sparse tags with finite reciprocal sum can recur on an entire core, fail to fill it, and still be logarithmically approximable by the trivial row or label bound in special cases. The missing case has points hit in infinitely many core supports with finite tag weight, without a useful way to charge those tails uniformly on the integers. The replay checks the finite conditional products and literal tail and first-period containments; it is not a computation of the infinite example.

```js
const bank=[[5,25],[7,35],[5,7],[35],[5],[7]];
const P=[2,3,11,13,17,19];
let charts=0,crossChecks=0,endpoints=0;
for(let u=0;u<175;u++){
 const ps=P.filter((p,i)=>bank[i].some(d=>u%d===0));
 const Q=ps.reduce((r,p)=>r*p,1);
 let prod=ps.reduce((r,p)=>r*(p-1),1), count=0;
 for(let z=0;z<Q;z++)count+=Number(ps.some(p=>(u+175*z)%p===1));
 if(count!==Q-prod)throw Error("conditional product");
 charts++;crossChecks+=Q;
}
for(let J=0;J<=P.length;J++){
 for(let n=1;n<=4000;n++){
  const hit=(p,i)=>bank[i].some(d=>n>=d*p+2&&n%d===0&&n%p===1);
  const full=P.some(hit), prefix=P.slice(0,J).some(hit);
  if(full&&!prefix&&!bank.slice(J).some(ds=>ds.some(d=>n%d===0)))throw Error("uncovered tail");
  endpoints++;
 }
}
const B=[2,3,11,13,17,19];
for(let n=1;n<=4000;n++){
 let d=n;for(const p of B)while(d%p===0)d/=p;
 if(n%6===3&&!(n>=3*d&&n%2===1&&n%d===0))throw Error("large core hit");
 endpoints++;
}
console.log({charts,crossChecks,endpoints});
```

Output: `charts=175, crossChecks=1409550, endpoints=32000`.
