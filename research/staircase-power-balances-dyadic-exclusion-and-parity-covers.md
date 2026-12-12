# The adjacent power-balance towers end at squares

**Theorem.** For integer exponent \(p\ge3\) and \(r\ge2\), two adjacent arithmetic blocks of respective lengths \(r,r-1\), on one rational progression of positive stride \(d\), cannot have equal \(p\)-power sums at a positive pivot. This allows all rational starting values, so in particular excludes positive consecutive integer rows and their diagonal \(r=p\). The lengths \(r\) and \(r-1\) must be in the stated order, with the longer block first. This does not constrain unrestricted equal-power sums with the same lengths.

**Prior theorem.** The unit-stride nonexistence statement is Theorem 1 of [Felten–Müller-Stach (2015)](https://ems.press/journals/em/articles/13269). The rational-progression formulation follows from that theorem too: the normalized pivot is a root of the same monic integer polynomial, hence integral, so a positive normalized row is a unit-stride integer row. The proof below is an independent dyadic/real argument, with an explicit narrow real-root interval and the separate graph applications.

## The real gate (inherited, with an explicit interval)

Normalize by \(d\), write \(x\) for the last base on the longer side, \(A=r(r-1)\), and \(S_j=\sum_{i=1}^{r-1}i^j\). Reflection about \(x\) gives
\[
D_p(x)=x^p-2\sum_{j\text{ odd}}\binom pj S_jx^{p-j}.
\]
Dividing by \(x^p\) gives a strictly increasing function from \(-\infty\) to 1 on \(x>0\), so the positive real zero is unique. For \(p=1,2\) the positive pivots \(A,2A\) give the familiar consecutive rows. The first bases at unit stride are \((r-1)^2\) and \((r-1)(2r-1)\).

For \(p\ge3\) put \(b=pA\), \(x=b+\delta\), \(c=(p-1)(p-2)/(12p)\) and \(t=(p-3)/12\). The first unmatched term beyond \(b\) is \(c(b/x)^2\), since \(S_3=A^2/4\). Successive odd terms have ratio at most \(1/(20r^2)\) after this term: the binomial ratio for \(j\mapsto j+2\) is at most \(p^2/20\), \(S_{j+2}/S_j\le(r-1)^2\), and \(x>b=pr(r-1)\). Let \(\rho=1/(20r^2)\). Thus
\[
c\left(1-\frac{2c}{b(1-\rho)}\right)\le\delta\le\frac{c}{1-\rho}.
\]
In the lower bound use \((1+u)^{-2}\ge1-2u\) and the upper bound on \(\delta\). For \(r\ge\lceil p/2\rceil\), the upper error \(\delta-c\) is bounded by \(p/[12(20r^2-1)]\le p/[12(5p^2-1)]\). For \(p\ge4\) the lower error \(c-\delta\) is less than \((80/79)/[18(p-2)]<1/(6p)\), using \(A\ge p(p-2)/4\); for \(p=3\) use \(\delta>0\) directly. As \(c=t+1/(6p)\), these imply
\[
t<\delta<t+\frac1{12}.
\]
Neither endpoint progression admits an integer strictly inside: \(12t\in\mathbb Z\). For the remaining small even exponent \(p=4\), there is no tail and \(0<\delta<c=1/8\) for all \(r\).

This real gate refines the wide-width exclusion in the [December 9 proof](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/consecutive_power_balance_and_parity_gap_20261209.md). The new step below supplies a complementary minimum width; it does not assume that earlier all-power nonexistence was known. For general square intervals see [Gurvich–Naumova](https://arxiv.org/abs/2508.06598v4); adjacency is an extra restriction here.

## The dyadic gate (closes the remaining widths)

Let \(v=v_2\), and \(U_q(m)=1^q+3^q+\cdots+(2m-1)^q\). Exactly,
\[
v(U_q(m))=\begin{cases}v(m)&q\text{ even},\\2v(m)&q\text{ odd}.\end{cases}
\]
For odd \(m\) the sum is odd. For even \(q\), on doubling \(m\), compare the first block of odd integers with its translate by \(2m\). The difference of the two sums is divisible by \(2^{v(m)+2}\): the first binomial coefficient is even and terms of degree at least two in \(2m\) have sufficient valuation. Thus \(U_q(2m)\equiv2U_q(m)\pmod{2^{v(m)+2}}\). For odd \(q\), on doubling pair each \(j\) in the first block with \(4m-j\). The leading term is \(4mq\,U_{q-1}(m)\) of valuation \(2+2v(m)\), and the terms of degree at least two in \(4m\) have strictly larger valuation. Induction proves both formulas (including \(q=0\) in the even case).

A rational root of \(D_p\) is integral by monicity and even by reduction modulo 2. Set \(m=\lfloor r/2\rfloor\), the number of odd distances \(i\) in the reflected arms. Split into odd and even distances:

* For odd \(p\), the odd-distance contribution has exact valuation \(1+2v(m)\). In the binomial expansion the \(j=p\) term has that valuation, and the smaller odd \(j\) carry at least two extra powers of 2 from \(x^{p-j}\). All even-distance terms and the center are multiples of \(2^p\), since their bases are even. Thus a root requires \(2^{{(p-1)}/2}\mid m\).
* For even \(p\), divide by the nonzero \(x\) first. The term with \(j=p-1\) in the odd-distance contribution has valuation \(1+v(p)+2v(m)\). Each other odd \(j\) adds at least two powers from \(x^{p-j-1}\) and cannot lose a power from its coefficient, because \(j\binom pj=p\binom{p-1}{j-1}\) with \(j\) odd. At even distances the resulting terms are divisible by \(2^{p-1}\) (the powers of \(x\) and the distance have total degree \(p-1\)); so is the center \(x^{p-1}\). Thus a root requires \(2v(m)\ge p-2-v(p)\).

As \(r\ge2m\), these force \(r\ge\lceil p/2\rceil\) for odd \(p\ge3\), and for even \(p\ge6\). For \(p=6,8,10\) this follows by substitution. For even \(p=2s\ge12\), use \(v(p)\le s\) and \(2^{s/2}\ge s+1\) to see \(r\ge2^{(p-v(p))/2}\ge s+1\). The real gate rules these out; \(p=4\) was handled above. This proves the theorem.

The adjacent condition is essential. For distinct free bases we checked \(31^3+35^3+37^3=39^3+40^3\) and \(2^4+4^4+10^4+11^4=3^4+8^4+12^4\). Their dilates give infinite families in those degrees; this is not an all-exponent construction or classification. As a next test, permit one extra gap and check which terms survive the parity gate when the arms cease to be exact reflections.

## Four different things parity can preserve

* **Staircase area vs. position.** Let \(S_N=\{(i,j)\in\mathbb Z_{\ge0}^2:i+j<N\}\). In \(S_{N+2}\), keep \(S_N\) in place to expose two hypotenuse diagonals (lengths \(N+1,N+2\)); translate \(S_N\) by \((1,1)\) to expose the two coordinate legs, with one common corner. Both boundaries have \(2N+3\) cells. Their sums of the original grade \(i+j\) differ by \(N(N+1)\), so the two readings do not preserve that grade. The area gnomons used for consecutive linear rows \([n^2,(n+1)^2-1]\) have size \(2n+1\), but the signed moment calculation is what supports the power theorem.
* **Tournaments.** An almost-regular tournament on \(2m\) vertices extends uniquely to a regular one on \(2m+1\) after adding a marked vertex: the new vertex beats precisely the old vertices of outdegree \(m\). Deletion is the inverse. The difference from the formal regular directed-triangle optimum is only \(n/8\) at even size \(n\), by the [score-moment identity](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/07-reflections/the-power-sum-triangle-faulhaber-and-the-odd-sector-klein-S330.md). It vanishes after dense normalization. In contrast, the skew sign matrix is exactly invertible at every even size (mod 2 it is \(I+J\)); it has exactly one rational null direction at every odd size (skew of odd order, with an invertible principal deletion). That is a parity distinction at every scale.
* **Topology vs. metric.** The bipartite double cover of \(K_n\) is the crown \(K_{n,n}\) minus the equal-index matching. The \(K_4\) crown is the cube; in the \(K_5\) crown use rows \(1,2,3\), columns \(3,4,5\), and replace the only missing cross edge by \(r_3-c_1-r_4-c_3\). This is a \(K_{3,3}\) subdivision, not a planar duality. Neither obstruction directly transfers to Hadwiger–Nelson: the cover is bipartite, and planar Euclidean unit-distance graphs cannot contain a \(K_{3,3}\) (two distinct centers have at most two common unit neighbors). [De Grey's unit-distance construction](https://arxiv.org/abs/1804.02385) uses geometric coloring constraints, not the abstract nonplanarity gate.
* **Degree-two Moore cycles and Collatz.** An odd cycle has a connected bipartite double cover of twice the length, while an even cycle lifts to two copies. The odd cycles \(C_{2D+1}\) attain the degree-two Moore bound at diameter \(D\). For the [archived Collatz sibling shift](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/collatz_three_bit_sibling_flow_20261005.md) \(s(x)=4x+1\), \(s^a(x)-x=(4^a-1)(3x+1)/3\), whose 3-adic valuation is \(v_3(a)\) by lifting or simple induction. Thus the residue cycles at all powers of three are a coherent family of odd Moore cycles. Toggling a bit at each step gives their connected even covers, surviving refinement: no continuous two-coloring of the shift on \(\mathbb Z_3\) toggles on each step, since any such coloring factors through a finite odd cycle. These edges join siblings with the same odd image, not forward Collatz orbits. [Berggren's tree](https://arxiv.org/abs/2304.05230) is a different carrier: decorating each parent and its three children by a \(K_4\) gives a planar finite-stage tree of tetrahedral blocks glued at vertices, not an infinite degree-two Moore graph.

## Exact replay

Copy this JavaScript into Node or an equivalent JS evaluator. It checks the moment valuations and odd contribution separately from the direct power-sum signs, the finite cover cycles, and the free-base examples. The finite checks are not the all-exponent proof.

```js
const assert=(v,m)=>{if(!v)throw Error(m)};
const nu=z=>{if(!z)return Infinity;let d=0;while(z%2n===0n){z/=2n;++d}return d};
const D=(p,r,x)=>{let q=BigInt(p),t=x**q;for(let j=1n;j<BigInt(r);j++)t+=(x-j)**q-(x+j)**q;return t};
let moments=0,oddpart=0,roots=0,brackets=0,cycles=0;
for(let q=0;q<=48;++q){let s=0n;for(let m=1n;m<=129n;++m){s+=(2n*m-1n)**BigInt(q);assert(nu(s)===(q%2?2:1)*nu(m),"moment");++moments}}
for(let p=3;p<=52;++p)for(let r=2;r<=57;++r)for(let x=2n;x<=16n;x+=2n){let O=0n,P=BigInt(p);for(let j=1n;j<BigInt(r);j+=2n)O+=(x-j)**P-(x+j)**P;const m=BigInt(Math.floor(r/2));assert(nu(p%2?O:O/x)===1+2*nu(m)+(p%2?0:nu(P)),"odd contribution");++oddpart}
for(let p=3;p<=96;++p)for(let r=2;r<=64;++r){let a0=BigInt(p*r*(r-1)),a=a0,b=a0+BigInt(p);assert(D(p,r,a)<0&&D(p,r,b)>0,"initial bracket");while(b-a>1n){const c=(a+b)/2n,v=D(p,r,c);assert(v!==0n,"integer root");if(v>0)b=c;else a=c}assert(D(p,r,a)<0&&D(p,r,b)>0,"integer signs");++roots;if(r>=Math.ceil(p/2)){const offset=Math.floor((p-3)/12);assert(a===a0+BigInt(offset),"wide crossover");++brackets}}
for(let k=1;k<=9;++k){const M=3**k,seen=new Set();let n=0,e=0;for(let i=0;i<2*M;++i){const v=2*n+e;assert(!seen.has(v),"lift repeats");seen.add(v);n=(4*n+1)%M;e^=1;++cycles}assert(!n&&!e,"lift return")}
for(const [p,L,R] of [[3,[31,35,37],[39,40]],[4,[2,4,10,11],[3,8,12]]]){let P=BigInt(p);assert(L.reduce((a,b)=>a+BigInt(b)**P,0n)===R.reduce((a,b)=>a+BigInt(b)**P,0n),"free bases")}
console.log({moments,oddpart,roots,brackets,cycles});
```
