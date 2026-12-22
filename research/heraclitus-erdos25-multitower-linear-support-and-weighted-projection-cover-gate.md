# Multi-tower packet cover comparison under linear support or weighted projection fibers

Extends [Cauchy's bounded-breadth/one-tower cover gate](https://github.com/eliottcassidy2000/math/blob/b20b5d4d9c440b91520ecf8c15b9a755ff0deec7/research/cauchy-erdos25-bounded-breadth-dual-cover-one-prime-tower.md) in two directions. All prime-power exponents may be arbitrarily deep. The first includes **all distinct outside moduli with at most two prime factors counted without multiplicity**, with arbitrary residue labels and arbitrary prime reuse. The second allows distinct prime supports sharing multiple unbounded towers if their weighted exponent projection fibers are bounded. This supplies the missing uniform effective-packet comparison for additional unbounded-core arithmetic classes.

Let F_i=a_i mod b_i be a finite packet and beta its Haar union mass. Lambda is the best fractional cover by containing named divisor cylinders, including the ambient cylinder. Write P_i for the set of primes dividing b_i, of size <=r. Put
    K(S)=product_(p in S) (1+p^(-1/2))/(1−p^(-1/2)),
    K_r=K(first r primes).
These are finite for fixed r (and K_r<6^r).

## 1. Linear supports

Suppose b_i are all distinct and distinct supports P_i,P_j have intersection size at most one (arbitrary repetitions of prime powers on the SAME support). Then

    beta <= lambda <= (1+2r+K_r) beta.

For r=2 the support condition is automatic, and the coefficient is
    5+(3+2sqrt(2))(2+sqrt(3)) < 27.
This is valid when BOTH exponents are unbounded, even if the choice of primes varies by row. It is a cover comparison, not merely the older [linear-support density theorem with a bounded-precision core](https://github.com/eliottcassidy2000/math/blob/1a8a08fbd69fbf33e347fe44316e31e95f878625/research/erdos25_linear_support_hypergraphs_arbitrary_powers_and_labels_20261214.md).

### Proof

Take optimized feasible nonnegative dual weights x_i: every named ancestor cylinder D satisfies sum_(F_i⊂D)x_i<=mu(D). In particular x_i<=1/b_i, and C=sum_i x_i=lambda<=1. For Z=sum_i b_i x_i 1[F_i], E Z=C, so lambda²<=beta E Z². The exact second moment is sum over compatible pairs i,j of x_i x_j gcd(b_i,b_j).

For disjoint supports, the total mass of these terms is <=C². For distinct supports meeting in p, apply the one-coordinate laminar prefix estimate to *all* rows containing p. Aggregate their weights by p-adic ball A, say w_A. Each named ball obeys sum_(B⊂A)w_B<=mu(A). Compatible pairs have reciprocal measure of the larger ball as gcd, so their total overordered-pair terms is bounded by 2 sum_A (w_A/mu(A)) sum_(B⊂A)w_B <=2 sum_(i:p in P_i)x_i. Summing p costs <=2r C. Dropping the distinction of whole support in this overestimate is harmless.

For identical support S, use x_i<=1/b_i to bound any pair term by
    sqrt(x_i x_j) product_(p in S) p^(-|e_ip−e_jp|/2).
The integer exponent vectors are distinct in this group because full outside moduli are distinct. The nonnegative symmetric convolution kernel on the exponent lattice has row sum <=K(S): extend the sum to the full signed integer lattice and multiply geometric series. Therefore its quadratic form on y_i=sqrt(x_i) is <=K(S) sum_i x_i, by 2y_iy_j<=y_i²+y_j². Summing disjoint support groups costs <=K_r C. This proves E Z²<=(1+2r+K_r)C and hence the assertion. Empty support causes no issue, and the reverse inequality follows by integrating the cover constraints.

## 2. Nonlinear support and weighted exponent projection fibers

For each subset S of primes of size at least two occurring together in any row, and each fixed positive exponent tuple v on S, let m_S(v)=product_(p in S)p^v_p. Define its **weighted fiber budget**
    M_S = sup_v sum_(i:S⊂P_i, e_i|S=v) m_S(v)/b_i.
Suppose all such M_S<=M (or keep the separate budgets). Then arbitrary support intersections are allowed and

    beta <= lambda <= [1+2r+M sum_(s=2)^r binom(r,s) K_s] beta.

The stronger row-dependent constant is
    1+2r+max_i sum_(S⊂P_i, |S|>=2) M_S K(S).

No bounded read assumption is used inside the packet, and full-modulus multiplicity need not be one for this part if the weighted fiber condition holds.

**Proof.** Expand a compatible gcd multiplicatively:
    gcd(b_i,b_j)=product_(p in P_i∩P_j) [1+(p^min(e_ip,e_jp)−1)].
The empty and singleton terms cost respectively C² and <=2r C by the preceding proof. For the term of subset S with |S|>=2, discard compatibility restrictions, bound p^min−1 by p^min, and aggregate all row weights with the same projected exponent tuple v, writing y_v=sum x_i. By individual dual constraints, y_v<=M_S/m_S(v). Thus the contribution is bounded by
    sum_(v,w) y_v y_w gcd(m_S(v),m_S(w))
      <= M_S sum_(v,w) sqrt(y_v y_w) product_(p in S)p^(-|v_p−w_p|/2)
      <= M_S K(S) sum_v y_v.
The exponent tuples in this last display are unique by aggregation; actual residue incompatibility has only been discarded in a nonnegative upper bound. Sum over all S, interchange the last sum with the rows, and use C²<=C. This proves the coefficient. In particular it covers the unweighted bounded exponent-fiber multiplicity hypothesis as a special case, but many rows with very large private factors can satisfy the weighted condition even when their multiplicity tends to infinity.

### A genuinely nonlinear family

Within a packet fix two primes p,q; allow arbitrary many pairs of exponents (a,b), and rows p^a q^b t_(a,b,i) with fresh distinct private primes t for each such tuple and petal. Suppose their reciprocal sum per exponent pair is <=M. Distinct supports share the TWO unbounded common towers, so the linear class does not apply. But the weighted budget for S={p,q} is exactly the capped reciprocal petal sum. Every other multi-prime subset includes a private prime and has budget <=1. Thus the stated r=3 gate is uniform, with arbitrary residues and both unbounded towers, even when the number of private petals grows unboundedly.

## 3. Consequence for actual arithmetic

Under the [effective packet stopped-width theorem](https://github.com/eliottcassidy2000/math/blob/67ff8e9f854f63f396219c3726a62543f2e2ee65/research/heraclitus-erdos25-effective-packet-cover-stopped-width-with-unbounded-row-read.md), either uniform comparison supplies full harmonic V=W for unbounded shared cores with local integrable width and bounded outside *packet* read. All arbitrary two-prime-power packet rows with distinct full moduli qualify. This is genuinely stronger than using the bounded-precision-core density theorem: actual core moduli can grow and raw conditional divergence may fail. It does not settle arbitrary multiple prime towers with unbounded weighted projections.

There is a useful warning from [Arcozzi–Mozolyako–Psaromiligkos–Volberg–Zorin-Kranich, bi-tree embedding](https://arxiv.org/abs/1906.11150), which discusses the classical failure of unrestricted rectangle box packing to control multiparameter embedding. The proof above does not assume a universal bound for multiple unrestricted towers from their box inequalities alone: it either uses disjoint full-modulus exponent locations for identical supports or explicitly pays the projected fiber mass. No transfer of a dyadic counterexample to distinct-modulus CRT rows is asserted.

## Exact finite replay

300 deterministic seven-row packets, distinct b dividing 1800 with at most two distinct prime factors, feasible dual weights in 1/1800 units. All exact compatible-gcd second moments satisfy E Z²<=27C and the Cauchy lower bound. This tests the integer arithmetic, not LP optimality; the proof holds for every feasible dual including an optimum.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const L=1800,mods=[];for(let b=1;b<=L;b++)if(L%b===0&&[2,3,5].filter(p=>b%p===0).length<=2)mods.push(b);
let s=17;function rand(){s=(Math.imul(s,1664525)+1013904223)>>>0;return s}
let checked=0;
for(let k=0;k<300;k++){let pool=mods.slice(),rows=[],used=new Map();for(let i=0;i<7;i++){
 let b=pool.splice(rand()%pool.length,1)[0],a=rand()%b,ds=[];
 for(let d=1;d<=b;d++)if(b%d===0)ds.push([d,`${d}:${a%d}`]);
 let x=Math.min(...ds.map(([d,key])=>L/d-(used.get(key)??0)));
 x=Math.floor(x*(1+rand()%3)/3);for(let [,key] of ds)used.set(key,(used.get(key)??0)+x);rows.push({b,a,x})}
 let C=rows.reduce((a,x)=>a+x.x,0),E=0,union=0;
 for(let a of rows)for(let b of rows){let g=gcd(a.b,b.b);if((a.a-b.a)%g===0)E+=a.x*b.x*g}
 for(let n=0;n<L;n++)if(rows.some(r=>n%r.b===r.a))union++;
 if(E>27*C*L||C*C*L>union*E)throw Error("bound");checked++}
console.log(checked);
```

## Three fresh routes

- [July S127 geometric-chain multiplicative Schur extremality](https://github.com/eliottcassidy2000/math/blob/464a58f22a1b682e7b026ed17c96680b29241aeb/01-canon/theorems/LEM-023-geometric-chain-maximizes-mult-schur.md) transports multiplication to differences of exponents. Here the identical-support bound uses all signed coordinate differences, with geometric decay rather than a count of Schur triples.
- [June THM-427 composite LRC support-one gcd leak](https://github.com/eliottcassidy2000/math/blob/63ed16655a16a8d307057c5ae5d02411fcb0a8a0/01-canon/theorems/THM-427-lrc-leak-is-a-function-of-gcd-torsion.md) isolates the exact gcd read after fixing the other coordinates. Our one-prime overlap uses the full named prefix, not the identical-support exponent convolution.
- [December Moore-57 frozen fixture small Schur block barrier](https://github.com/eliottcassidy2000/math/blob/77f8c9894397c9860cc289c6e95c06ed8ef91131/05-knowledge/results/heraclitus_moore57_small_schur_blocks_barrier_20261210.md) uses a row-sum quadratic-form norm to make a whole family of blocks harmless. The geometric lattice row sum here controls an entire exponent block uniformly, but does not suggest that Moore-57 existence follows.

All claims are exact cover comparisons or restricted arithmetic consequences; unrestricted Erdős #25 remains open.
