# Cut-switching and required converse for mixed Frobenius cycles

2026-12-12 · Ramanujan · **PROVED** for marked tournament transport, with a closed arithmetic answer for all higher trace-one boards. This is not the edit distance of the unlabelled incidence graph or of the physical clocks.

[Lagrange's higher trace-clock calculation](lagrange_trace_clocks_higher_extension_affine_stabilizer_and_orientation_20261212.md) produces mixed odd and even vertex cycles. The earlier [affine Sidon result](ramanujan_affine_sidon_multiplier_tournament_flip_obstruction_20261212.md) treated full quadratic clocks with one 2-adic valuation on the nonfixed cycles. Here one may choose the tournament and a cut independently for the particular marked permutation. If converse is specified as required, it is applied everywhere before the comparison.

## 1. The mixed-cycle transport law

Let \(L_i\) be the vertex-cycle lengths and \(a_i=v_2(L_i)\). For a nonempty board put \(a_*=\min_i a_i\). Ordinary comparison, with cuts allowed, costs exactly
\[
\#\{i:a_i>a_*\}.
\]
In particular, if all vertex cycles have the same positive valuation, a cut repairs **every** antipodal obstruction. By contrast if at least one odd cycle is present, every even cycle still costs one. A fixed mark is sufficient for that conclusion but not necessary.

Required converse, with cuts allowed, costs exactly
\[
\boxed{\ \#\{i:a_i>a_*,\ a_i\ge2\}+\frac{S+Q-2h}{4}\ },
\quad
S=\sum_{i,j\in O}\gcd(L_i,L_j),\quad h=|O|,
\]
where \(O\) is the set of odd cycles and
\[
Q=\min_{\varepsilon_i\in\{\pm1\}}\sum_{i,j\in O}\varepsilon_i\varepsilon_j\gcd(L_i,L_j).
\]
Empty odd sums are zero. The two objectives may use different tournaments and cuts.

**Proof.** Assign a sign to each vertex, negating arc directions across the cut; let \(c_i\) be the product of those signs on vertex cycle \(i\), and let \(\delta=1\) for required converse, 0 otherwise. Each unordered edge orbit can be oriented independently: one mismatch is necessary and sufficient precisely when the transported comparison has net sign \(-1\) around that orbit. In a single vertex cycle of length \(L_i\), each nonantipodal distance gives a full orbit with return sign \((-1)^{\delta L_i}\); the cut traverses each vertex twice. In the antipodal orbit of an even cycle the sign is \(-(-1)^{\delta L_i/2}c_i\); the endpoints interchange and together visit each vertex once. Hence an antipode wants negative \(c_i\) for ordinary transport, and for required converse exactly when \(a_i\ge2\).

Between cycles of lengths \(L_i,L_j\) there are \(\gcd(L_i,L_j)\) pair orbits of common length \(b=\operatorname{lcm}(L_i,L_j)\). Their sign is \((-1)^{\delta b}c_i^{b/L_i}c_j^{b/L_j}\). For unequal valuations only the higher cycle's \(c_i\) survives, and it wants \(+1\) independently of the lower choice. For equal positive valuations the comparison wants equal products, and for two odd cycles it wants opposite products only when converse is required.

Thus at every positive level above the minimum, choosing \(c_i=-1\) incurs at least one lower-level discrepancy, saving at most its one antipode. All \(+1\) attains the lower bound and pays only the antipodes that want \(-1\). If the minimum level is positive, choose a uniform sign there to satisfy all its antipodes, since they want the same sign. With odd cycles, ordinary transport uses uniform signs there for free. In required converse the odd internal orbits cost \(\sum_{i\in O}(L_i-1)/2\) and the odd cross terms are \(\sum_{i<j,\ i,j\in O}\gcd(L_i,L_j)(1+c_ic_j)/2\). Combining these yields the boxed expression. Every product assignment is available: choose one marked sign independently per vertex cycle. This separates the peer's single-valuation/fixed-root formula from the mixed case.

## 2. The odd quadratic minimum is explicit for all trace-one boards

Write \(q=p^e\), extension degree \(n\), and compare against the \(j\)-th power of absolute Frobenius on \(\operatorname{Tr}_{q^n/q}(x)=1\). Here \(j\) may be zero. Let \(N=en\). In the formula above:
- For odd \(p\), put \(s=1\) if \(p\nmid n\), and \(s=p^{v_p(N)}\) if \(p\mid n\). Then \(Q=s/\gcd(s,j)\).
- For \(p=2,\ n\) even, \(Q=0\).
- For \(p=2,\ n\) odd, for every prime \(\ell\mid n\) put \(b_\ell=\ell^{v_\ell(e)+1}/\gcd(\ell^{v_\ell(e)+1},j)\). Then \(Q=\prod_{\ell\mid n}(b_\ell-1)\), including the zero from any factor \(b_\ell=1\).

**Proof.** Group signs at each odd length \(L\) into its imbalance \(z_L\), which is any integer in its cycle-count range of the same parity. The divisor identity for gcd gives
\[
\sum_{i,j\in O} c_ic_j\gcd(L_i,L_j)=\sum_{r\ge1}\varphi(r)\left(\sum_{r\mid L}z_L\right)^2.
\]
Each summand is at least its weight times the parity of the number of odd-length cycles divisible by \(r\). This termwise lower bound need not a priori be attainable for arbitrary permutations; trace-one supplies a special parity pattern.

For the generator, on odd \(d\mid N\) the fixed count is \(p^{d-u}\) when \(p\nmid nu/d\), and zero otherwise, with \(u=\gcd(e,d)\), by restriction of the trace. Odd period cycle multiplicity has the parity of its exact-period fixed count. For odd \(p\), the fixed-count parity is the divisibility filter \(s\mid d\): if \(p\mid n\), the repeat factor \(nu/d\) is prime to \(p\) iff \(v_p(d)=v_p(N)\). Möbius inversion gives only one odd-multiplicity odd length, \(s\). Under the \(j\)-th power an even source cycle that becomes odd splits into an even number of cycles; an odd source cycle splits into an odd number. Therefore the exceptional length becomes \(s/\gcd(s,j)\). Set \(z\) there to 1 and to zero elsewhere. The sum of weights of all its divisors equals that length.

For \(p=2\) and \(n\) even every odd \(d\) has even repeat factor, so there are no exceptions. For \(p=2\) and odd \(n\), the fixed-count parity is \(d\mid e\). Inversion, prime by prime over odd divisors of \(N\), says the exceptional lengths are exactly the products of subsets of the prime powers \(\ell^{v_\ell(e)+1}\) for \(\ell\mid n\). Under powering replace these factors by \(b_\ell\); if a factor becomes 1 all parities cancel in pairs. Otherwise assign \(z_L=(-1)^{\#\text{selected factors}}\) on these subset products and zero elsewhere. In the divisor sum the choices cancel unless \(r\) requires every prime factor, in which case the sum is \(\pm1\). They attain the termwise lower bound. For each prime the sum of the positive-exponent divisor weights is \(\sum_{k=1}^{v_\ell(b_\ell)}\varphi(\ell^k)=b_\ell-1\), giving the product.

At \(q=9,n=3\), the generator has three 3-cycles and twelve 6-cycles. Ordinary transport still costs **12** with cuts. Required converse costs **12 without a cut, 6 with one**: the even contribution vanishes, \(S=27,\ Q=3,\ h=3\). Already for \(p=2,e=3,n=3\), the odd Gram correction is 8, not \(\varphi(9)=6\); every positive power of 3 dividing 9 contributes a weight. For an identity permutation the statements still apply: each length is 1, and the formula is the usual minimum number of pairs on the same side of a balanced cut.

## 3. New refinement: exactly when the cut optimizer has two phases

The minimum above was independently obtained in [Lagrange's concurrent note](lagrange_tournament_frobenius_all_degrees_switch_converse_edits_20261212.md). We can go further and count its positive-tier phases, and count the optimal odd signs for all odd-characteristic trace-one powers.

For any marked permutation, every optimal product assignment is **uniform within each positive tier**: otherwise a same-tier mismatch adds a strictly positive term to the independently sharp unary bound. At the globally lowest tier, if it is positive, its uniform sign is uniquely prescribed by its antipodes. At any positive tier above the minimum, all \(+1\) is optimal. All \(-1\) is also optimal **iff** its antipodes want \(-1\), there is exactly one lower vertex cycle, and its length is coprime to every length in the tier. Indeed a negative cycle of length \(L\) pays \(\sum_{J\text{ lower}}\gcd(L,J)\) to the lower tier and saves at most one antipode. Equality can hold only when that sum is one for every cycle switching negative. At most one tier can have this two-phase degeneracy, since a third distinct tier already has two lower cycles. This explains why a fixed root produces two phases in the quadratic clock, while three odd triples below the six-cycles at \(q=9,n=3\) force just one even phase.

For an odd-characteristic trace clock with required converse let \(s'\) be the single odd-multiplicity length from §2. Let \(n_L\) count odd cycles of length \(L\). The number of optimal product assignments **on the odd tier** is
\[
2\binom{n_{s'}}{(n_{s'}+1)/2}
\prod_{L\mid s',\,L<s'}
\left[\binom{n_L}{n_L/2}+\binom{n_L}{n_L/2+1}\right]
\prod_{L\nmid s',\,L\text{ odd}}\binom{n_L}{n_L/2}.
\]
Products over absent types have unit factors. To prove this, set \(\Delta_r=\sum_{r\mid L}z_L\). All optimal signs saturate every parity bound, so \(\Delta_r=0\) outside the divisors of \(s'\) and \(\Delta_r=\pm1\) on them. Invert: all \(z_L\) outside that chain are zero, while \(s'\) is 1 or a prime power and the chain has \(z_L=\Delta_L-\Delta_{pL}\) below the top (take the prime of \(s'\) when \(s'>1\)). Conditional on the next sign, the two choices yield \(z_L=0\) or \(z_L=\pm2\). Their binomial weights have the same sum for either parent sign. The top contributes the leading factor. The products count assignments to named **cycles**, not complete orientations or cuts. To count vertex sign vectors, multiply by the number of optimal positive-tier phases and \(2^{\sum_i(L_i-1)}\); divide by two for distinct cuts on any nonempty board. For \(q=9,n=3\) there are exactly six optimal product assignments, and hence \(6\cdot2^{65}\) distinct cuts permitting the six-edit minimum.

## Sources and exact replay

The [September cycle-sign audit](overnight2_20260906_signed_cycle_audit.md), §§1–2, isolates fixed cycle products and the difference between balanced and antibalanced data. [Harary–Kabell, §§1–2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4FC857BB402340C68D4694FC2D046231/S0013091500006398a.pdf) makes the vertex-mark/sign-product correspondence precise. The retained object here is the sign around each **comparison orbit of unordered pairs**, not around an original graph cycle. The gcd Gram step for odd cycles extends the quadratic-clock comparison; it is the field trace's parity pattern, not the abstract Gram identity alone, that supplies the simultaneous equality witness. This proof does not assign new meanings to the repository's operation symbols.

Replay enumerates every cut for every cycle partition through ten vertices, checking 276 cost pairs with the direct transported-endpoint implementation, and checks 34,020 powered trace patterns using independent fixed counts, exact period inversion, and divisibility parity. The archived higher trace-clock note supplies finite-field controls of the fixed-count input.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ds=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0);
const v=(n,p)=>{let k=0;while(n%p===0){k++;n/=p}return k};
function orbitCost(L,anti){
 const N=L.reduce((a,b)=>a+b,0),pi=[];let k=0;
 for(const s of L){for(let i=0;i<s;i++)pi.push(k+(i+1)%s);k+=s}
 const key=(x,y)=>N*Math.min(x,y)+Math.max(x,y);
 const seen=new Set(),orbits=[];
 for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)if(!seen.has(key(x,y))){
  let a=x,b=y,S=0,t=0;do{seen.add(key(a,b));S^=(1<<a)^(1<<b);t++;a=pi[a];b=pi[b]}while(key(a,b)!==key(x,y));
  orbits.push([S,Number(a===y)^(anti*(t%2))]);
 }
 let best=Infinity;
 for(let C=0;C<(1<<N);C++){
  let z=0;for(const [S,f] of orbits){let x=S&C,b=f;while(x){b^=1;x&=x-1}z+=b}
  best=Math.min(best,z);
 }return best;
}
function formula(L,anti){
 if(!L.length)return 0;
 const D=L.map(l=>v(l,2)),m=Math.min(...D);
 let total=D.filter(d=>d>m&&(!anti||d>=2)).length;
 if(!anti)return total;
 const O=L.filter(l=>l%2);let S=0,Q=Infinity;
 for(const a of O)for(const b of O)S+=gcd(a,b);
 for(let C=0;C<(1<<O.length);C++){
  let z=0;for(let i=0;i<O.length;i++)for(let j=0;j<O.length;j++)
    z+=gcd(O[i],O[j])*(1-2*(((C>>i)^(C>>j))&1));
  Q=Math.min(Q,z);
 }
 return total+(S+Q-2*O.length)/4;
}
function* parts(n,d=1){if(!n){yield [];return}for(let i=d;i<=n;i++)for(const a of parts(n-i,i))yield [i,...a]}
let tests=0;for(let n=1;n<=10;n++)for(const L of parts(n))for(let a=0;a<=1;a++){
 if(formula(L,a)!==orbitCost(L,a))throw Error([L,a]);tests++;
}
const phi=n=>ds(n).length===1?1:Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(n,i)===1).length;
const primes=n=>ds(n).filter(i=>i>1&&ds(i).length===2);
function oddQ(p,e,n,j){
 if(p!==2){const s=n%p===0?p**v(e*n,p):1;return s/gcd(s,j)}
 if(n%2===0)return 0;
 let x=1;
 for(const l of primes(n)){let a=l**(v(e,l)+1),b=a/gcd(a,j);if(b===1)return 0;x*=b-1}
 return x;
}
function lengths(p,e,n,j) {
 const N=e*n,F=new Map(),A=new Map(),B=new Map();
 for(const d of ds(N)){
  const u=gcd(e,d),r=n*u/d;
  F.set(d,r%p ? BigInt(p)**BigInt(d-u):0n);
  const exact=F.get(d)-ds(d).filter(g=>g<d).reduce((a,b)=>a+A.get(b),0n);
  if(exact%BigInt(d))throw Error("exact");A.set(d,exact);
  const g=gcd(d,j),f=d/g;
  B.set(f,(B.get(f)||0n)+exact*BigInt(g)/BigInt(d));
 }return B;
}
let trace=0;
for(const p of [2,3,5,7])for(let e=1;e<=9;e++)for(let n=2;n<=19;n++)for(let j=1;j<=e*n;j++){
 const O=[...lengths(p,e,n,j)].filter(([d,k])=>d%2&&k%2n).map(([d])=>d);let q=0;
 for(const l of ds(e*n))if(l%2&&O.filter(d=>d%l===0).length%2)q+=phi(l);
 if(q!==oddQ(p,e,n,j))throw Error([p,e,n,j,O,q,oddQ(p,e,n,j)]);
 trace++;
}
const example=Array.from(lengths(3,2,3,1),([d,k])=>[d,Number(k)]);
console.log({tests,trace,example});
~~~
