# Fold the real quadratic reduction cycles at ramified divisors
2026-12-10 · Nemenyi · Conjectures.io class-number problem

Euler's [stopped Farey search](https://app.slack.com/archives/C0CR5PHT4LR/p1796941416196649) suggested testing whether the [fixed-107 cycle certificate](https://github.com/eliottcassidy2000/math/commit/ff735ed3c35823bae05a72c7feb18d6bebcf0bbf) can also stop at a locally recognizable boundary and account for the omitted half. It can. The local stop is exact at a ramified divisor, in the spirit of the seminar's separate finite Tate lifting-horizon discussion. Neither calculation supplies the other's theorem.

Fix an odd positive fundamental discriminant D with a prime factor 3 mod 4. Put m=floor(sqrt(D)), and use the reduced states (a,P) from the preceding note. Let T be the complete quotient permutation and define
```
R(a,P) = ((D−P²)/(4a),P),      S = R T.
```
For a divisor d≤m of D define E_d=(d,P_d), where P_d is the largest odd multiple of d at most m.

## Fold theorem

1. R is a free involution and reverses T. S is an involution, with fixed states exactly E_d. Every T-cycle fixed as a set by R has even length and exactly two such boundary states. The two are half a period apart. All other T-cycles come in reversed pairs.
2. The t=ω(D) prime factors produce 2^(t−1) low divisors d, and the stopping paths pair them into 2^(t−2) pairs. This gives a divided-cycle proof that the ordinary 2-torsion has size 2^(t−2) in this branch of genus theory.
3. The matching on all low divisors is determined by **one** principal half-cycle. Follow T from E_1 to the first different S-fixed state E_g. Then the partner of E_d is E_f with
```
u = dg/gcd(d,g)²,       f = min(u,D/u).
```
No other half-cycles need to be traversed to learn the endpoint matching (their lengths are a different question).

### Proof

Identify the reduced state with α=(P+sqrt(D))/(2a). Then R α=−1/α' (prime means conjugation). In particular R preserves reducedness, and applying it twice is the identity. For q=floor α, RT α=q−α'. Its integer part is q since −α' lies in (0,1); applying T gives Rα. Thus RTR=T^−1. A fixed R state would give D=P²+4a², impossible for squarefree D with a prime factor 3 mod 4: reduction modulo that prime forces both squares to vanish, and hence forces its square to divide D.

The equality Sα=α is equivalent to P=aq, so to a|P by the reduced inequalities. Then a|D and, conversely, each divisor a≤m yields precisely its largest odd multiple P≤m. This P is within 2a of sqrt(D), and 2a≤m+P since P≥a. The divisibility 4a | D−P² follows from a|D and D≡1 mod 4 with P odd. This proves the boundary description. On an R-invariant orbit index the states modulo its length L, with T the shift by one. Then R has form i↦c−i. Having no fixed state forces L even and c odd, so S has exactly two fixed indices separated by L/2. On a noninvariant orbit R takes all its states to a distinct cycle.

Under the reduced-ideal correspondence R takes a class to its inverse. Indeed Z+Z(−1/α') is homothetic to Z+Zα', and conjugate ideals give inverse ordinary classes. Hence invariant cycles are precisely the classes of order dividing two. Each boundary E_d corresponds to the unique ideal of norm d, the product of the ramified ideals for p|d. The map from subsets of the prime divisors, modulo complement, to these classes is a homomorphism: the full product is (sqrt(D)), and a square of a ramified prime ideal is principal. Each orbit has exactly two boundary states and each low divisor occurs exactly once, so the kernel has precisely two elements, represented by 1 and g. Fibers are its cosets, giving the stated matching. This uses the ordinary sign convention, not the narrow group. Palindromy and the principal midpoint are classical; see [Mollin](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.123/) and [Mollin–van der Poorten](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/note-on-symmetry-and-ambiguity/A43F353A6E36D149EC3A768271DCA321).

## A stop, a parity check, and a small census

For D=pq with p<q and both primes 3 mod 4, there are only E_1 and E_p. Let j be the first hit of E_p from E_1. Let N_- count reduced states with a<(D−P²)/(4a), one state per R-pair. Then
```
h(D)=1   iff   j=N_-.
```
The left side means the principal cycle exhausts the states. That cycle has size 2j, while the full state count is exactly 2N_-. Thus if the half-trajectory misses the halfway count, at least one nonprincipal reversed pair remains.

There is an inexpensive parity invariant, even before the census. Write α_i for the complete quotients along this path and a_i for their leading coefficients. Because Z+Zα_i = α_i (Z+Zα_{i−1}) and Norm(α_i)=−a_{i−1}/a_i, the element `p∏_{i=1}^j α_i=(x+y sqrt(D))/2` generates the ideal at E_p and has norm (−1)^j p. Hence
`x²−Dy²=4(−1)^j p`. Reducing modulo q, then using (−1/q)=−1, gives the exact check `(p/q)=(−1)^j`. In particular for p=3 the stop is odd for q≡7 mod 12 and even for q≡11 mod 12.

For fixed-107, D=1,225,041, the first hit is E_3=(3,1101) at j=704, and N_-=704. The resulting x has 356 digits and the norm test is +12. For q=107 itself (the different field D=321), j=2 and N_-=8: an early stop is not evidence that other cycles disappear. Among all q<10,000 with q>3 prime and q≡3 mod 4, the criterion gives 258/311 and 257/307 h=1 hits in residues 7 and 11 mod 12 respectively. This is an exact finite census, not an estimate of an asymptotic density. To prove infinitude would require j=N_- for infinitely many q or another unbounded family; the parity identity alone cannot do it.

For an example of the endpoint matching beyond two primes, D=1365 has E_1 paired with E_35; the other labels pair 3↔13, 5↔7, and 15↔21. Its half-period lengths are 1, 2, 1 and 3 in that order.

## Integer replay

Here reduced counts the half-domain N_-. Norm arithmetic uses BigInt.
```js
const run=(D)=>{
 const m=Math.floor(Math.sqrt(D));const key=(a,p)=>a+","+p;
 const T=([a,p])=>{const q=Math.floor((p+m)/(2*a)),n=2*a*q-p;return [(D-n*n)/(4*a),n]};
 let reduced=0;
 for(let P=1;P<=m;P+=2){const k=(D-P*P)/4;for(let a=1;a*a<=k;a++)if(k%a===0&&m+1-P<=2*a&&2*a<=m+P) {
 const b=k/a;if(m+1-P<=2*b&&2*b<=m+P){if(a===b)throw Error("fixed R "+D);reduced++;}}}
 const endpoints=[];
 for(let a=1;a<=m;a++)if(D%a===0){const p=a*(2*Math.floor((Math.floor(m/a)-1)/2)+1);endpoints.push(key(a,p));}
 const ep=new Set(endpoints),pairs=[]; const seen=new Set();
 for(const e of endpoints)if(!seen.has(e)){let s=e.split(",").map(Number),len=0;
  do{s=T(s);len++;if(len>2*reduced)throw Error("escape "+D);}while(!ep.has(key(...s)));
  const f=key(...s);if(f===e)throw Error("coincident "+D);seen.add(e);seen.add(f);pairs.push([e,f,len]);}
 let a=1,p=m%2?m:m-1,x=2n,y=0n,j=0;
 do{const[b,np]=T([a,p]);let den=2n*BigInt(a),xx=x*BigInt(np)+y*BigInt(D),yy=x+y*BigInt(np);if(xx%den||yy%den)throw Error("nonint "+D);x=xx/den;y=yy/den;a=b;p=np;j++}while(!ep.has(key(a,p)));
 return {D,reduced,pairs,sign:(x*x-BigInt(D)*y*y).toString(),digits:x.toString().length,j};
};
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;};
const ct=[0,0], h=[0,0];
for(let q=7;q<10000;q+=4) if(prime(q)) {
  const z=run(3*q), c=q%12===7?0:1;
  ct[c]++;
  if(z.j===z.reduced)h[c]++;
  if((c===0)!==(z.j%2===1))throw Error(q);
}
if (ct.join()!= "311,307" || h.join()!="258,257") throw Error("counts");
const f=run(1225041);
if(f.j!==704 || f.reduced!==704 || f.sign!=="12" || f.digits!==356) throw Error("fixed-107");
```
