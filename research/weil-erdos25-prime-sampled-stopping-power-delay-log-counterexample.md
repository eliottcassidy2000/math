# Prime-sampled #25: power-delay rigidity and a sublogarithmic delay counterexample

**Proved, a variant on the actual sequence of primes.** The integer Erdős #25 remains open. Prime sampling changes the carrier from additive Haar to the unit group and needs an additional physical activation margin. This distinction is not an analogy based only on primality.

## 1. Power-delayed prime sample

Let U=prod_l Z_l^* with normalized product Haar mu, and C_i a unit residue cylinder a_i mod n_i, gcd(a_i,n_i)=1, one row per distinct n_i>=2. A row is active at a prime p only if p>=T_i, with arbitrary finite T_i>=n_i^kappa, fixed kappa>1. Define W=sum_i 1[C_i] on U and V(p)=sum_i 1[p>=T_i,p≡a_i mod n_i]. To represent a prime as a point of U, replace only its own p-adic coordinate by 1; every fixed cylinder eventually reads the literal residue, and every active row has modulus <p.

Factor n_i=g_i b_i with gcd(g_i,b_i)=1. Let A_i be the core cylinder modulo g_i. Put S=sum_i 1[A_i]/phi(b_i), D(x)=local inclusion-antichain width of distinct A_i containing x. Equal cylinders are pooled in the ancestor load (a lone factor 2 in a core period may be omitted on U). Assume

1. W=infinity almost surely on {S=infinity}.
2. Almost every finite-W point is in some periodic unit screen B with integral_B D<infinity.

Then under uniform prime sampling through X the joint laws of (unit address,V) converge to (x,W(x)). In particular the fraction of primes surviving all active rows converges to mu(W=0). This uses the same combinatorial stop as Euclid, Gauss and Littlewood, but the prime normalization and analytic domination are different. The same conclusion holds on every fixed macroscopic prime window (alpha X,beta X] with 0<=alpha<beta, by subtracting cumulative limits. The divergence condition follows, for example, if g_i consists of all factors from a designated shared prime set and outside primes occur in at most a fixed number of rows: conditional read-D Hölder gives no-hit probability at most the product of (1−1/phi(b_i))^(1/D) on every finite tail.

### Proof

Every fixed periodic screen on U has empirical prime frequency equal to its Haar mass, by the prime number theorem for arithmetic progressions. More importantly, the [Montgomery–Vaughan Brun–Titchmarsh inequality](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) implies a uniform activated cylinder domination. For any theta<1 and modulus q<=X^theta, normalized prime count in a reduced residue is <=C_theta/phi(q), where C_theta may be taken 4/(1−theta) for large X. A fixed screen of period M intersected with a core or full row of period g<=X^(1/kappa) gives a union of reduced residue classes modulo lcm(M,g)<=M X^(1/kappa). Choose any theta strictly between 1/kappa and 1. For all sufficiently large X, its activated prime fraction is bounded by C_theta times its exact unit Haar intersection. This bound is independent of g and its residue. For nonactive g, the count is zero.

Fix a screen B of period M with J=integral_B D finite. For the tail n_i>N and epsilon>0, put S_N=sum_tail 1[A_i]/phi(b_i). Stop at inclusion-maximal heavy cylinders A for which the sum of weights 1/phi(b_i) over tail rows with A_i containing A is >epsilon. Each cylinder has finitely many distinct ancestors, with the redundant mod-2 factor omitted, so maxima exist. At every x the maxima meeting x are incomparable and count <=D(x); they only meet {S_N>epsilon}. If a nonlight full row is active, its maximal heavy ancestor is active with prime threshold at least g^kappa by divisibility of effective core periods.

For the light rows (those not covered by a heavy ancestor), in any finite packet of light cores through x the minimal distinct cylinders are an antichain. Every row in the packet has at least one minimal descendant. The total weight of ancestors at each such descendant is <=epsilon. Thus the light load at x is at most epsilon D(x), by monotone passage through finite packets.

The periodic screen changes the full-row probability at most phi(M)-fold relative to the core screen:

    mu(B intersect C_i) <= phi(M) mu(B intersect A_i)/phi(b_i).

Indeed mu(C_i)=mu(A_i)/phi(b_i); any nonempty intersection B∩A_i has at least a 1/phi(M) fraction of A_i, because the quotient of the unit residue degrees at lcm(M,g_i) and g_i is <=phi(M). Hence the sum of light intersection masses <=phi(M)epsilon J. Uniform prime domination bounds the light active contribution by C_theta times this.

The sum of heavy maximal intersection masses is <=integral_B D 1[S_N>epsilon]<infinity. For each fixed ancestor, PNT in AP bounds the limit of its activated fraction by its Haar mass. The uniform domination allows dominated convergence for their sum (the family is fixed once N,epsilon are fixed). Hence

    limsup_X prime_fraction(B and any tail hit)
    <= C_theta phi(M) epsilon J + integral_B D 1[S_N>epsilon].

This inequality also holds with B replaced by B∩{W_K<=k}, a fixed periodic screen, changing M and J accordingly. For a subsequential joint limit, V>=W by finite-prefix comparison. On {W finite, V>W} every cutoff N has an extra activated tail hit. First let N→∞ for fixed epsilon,K,k: S_N decreases to zero where S finite and infinity where S infinite. Let epsilon→0 with K fixed; finally K→∞ and use assumption 1 and dominated convergence with integrable D on B. The mass of {W finite,V>W,W<=k} in B is zero. Take k→∞, then the countably many screens covering finite-W points; W=infinity forces V=infinity. The joint law is unique. This also proves natural (not merely harmonic) integer-sampled convergence of the previously stated integrable-width theorem by using the elementary activated count bound X/g in place of Brun–Titchmarsh.

## 2. Failure for every delay n(log n)^A with 0<=A<1

For every epsilon>0 there is a sequence of distinct moduli n_i and unit residues with sum_i 1/phi(n_i)<epsilon, such that on the primes at activation T_i=ceil(n_i(log n_i)^A) the limsup hit fraction is 1, while the liminf is <=epsilon. Thus even a summable unit-Haar bank fails in prime sampling at these delays. This is not a counterexample to the integer Erdős problem.

Use the elementary bound sum_{n<=Y} n/phi(n)<=C Y with absolute C<infinity: expand n/phi(n)=sum_{d|n} mu_Mobius(d)^2/phi(d) and bound its mean by the convergent product prod_l(1+1/(l(l−1))). Therefore in any interval [N,2N] at least a fixed positive fraction (e.g. half for sufficiently large N) of n satisfy phi(n)>=n/(8C).

At stage j set delta_j=2^(−j). Choose X_j so large that the modulus window

    [N_j,2N_j], N_j=floor(delta_j X_j/(8(log X_j)^A))

lies strictly above every previous modulus, and all its activations are at most delta_j X_j. The density of available moduli with phi(n)>=n/(8C) is positive uniformly, so their count is much larger than pi(X_j) once delta_j (log X_j)^(1−A) is sufficiently large. Assign a distinct one to every prime p in (delta_j X_j,X_j], using a_i=p mod n_i. These residues are units because p>n_i. All these primes hit.

The sum of unit-Haar row masses in this stage is at most

    8C pi(X_j)/N_j = O(delta_j^(−1)(log X_j)^(A−1)).

Choose X_j still larger to make this <=epsilon 2^(−j), and also ensure pi(delta_j X_j)/pi(X_j)<=2delta_j (PNT for fixed delta_j). At X_j at least 1−2delta_j of the primes hit, yielding limsup 1. The union of all unactivated unit cylinders has mass <=epsilon. After completing each finite stage choose an intermediate Y_j so large that the earlier rows' prime hit fraction is within 1/j of their Haar union mass, by PNT in AP. Choose N_{j+1}>Y_j so future rows cannot hit at Y_j. This gives liminf <=epsilon. No computational extrapolation is involved.

Power-delay sufficiency versus the strict A<1 log-delay counterexample leaves an interesting genuine-prime threshold gap. It cautions against an uncontrolled transfer of the prime-gap or Gilbreath model from an ordinary CRT density law. Neither Cramér-scale gap nor Gilbreath is proved.

## 3. Cross-domain sources and an exact finite geometry check

- [S66 ramified coset-cover](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/07-reflections/lrc14-the-proof-object-is-a-ramified-coset-cover-system-codex-S66.md) treats the quotient fibre as a named cover, rather than its scalar capacity; here ancestor modulus and actual activation must be retained.
- [Rule126 panel disintegration](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/littlewood-rule126-panel-disintegration-dimensions.md) distinguishes a conditional measure from its marginal; here unit Haar rather than additive Haar is mandatory.
- [Mondrian–Pell marked log rounding](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/mondrian-pell-marked-log-rounding-reduced-residue-wheel.md) strips forced order factors then reads a reduced-residue wheel. Its warning about different sampling measures is concrete here: integer activation cannot be copied to primes even for summable banks.
- Peer [Littlewood local integrable-width stop](https://github.com/eliottcassidy2000/math/blob/957644b79fe5a8bfcb7ee8a8cb464390bd4dda09/research/littlewood-erdos25-local-integrable-width-stopped-harmonic-rigidity.md) and [Euclid laminar stop](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md) supply the stopping skeleton. [MIT PNT in AP notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf) and original [Brun–Titchmarsh paper](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) supply the analytic inputs.

Finite replay: 400 random 18-row unit boards mod 2310, with every one of its 480 units read. Exact integer unit cardinalities verify the screen factor inequality on 7200 rows. The light ancestor certificate at 192000 addresses is verified by rational reciprocal weights (the JS replay uses floating representations of these small rational weights and a tolerance, not an asymptotic prime assertion).

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const P=2310,U=Array.from({length:P},(_,x)=>x).filter(x=>gcd(x,P)===1),ph=U.length;
let s=17,rand=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>8)%n};
let divs=Array.from({length:P},(_,i)=>i+1).filter(i=>P%i===0);
let tests=0,points=0,ratios=0;
for(let t=0;t<400;t++){
 let rows=[];
 for(let j=0;j<18;j++){
  let g=divs[rand(divs.length)],a=U[rand(ph)]%g;
  let b=[2,3,5,7,11].filter(p=>g%p!==0),q=b.length?b[rand(b.length)]:1;
  let z=U[rand(ph)]%q,mask=U.map(x=>x%g===a);
  // 120 clears the denominators 1,2,4,6,10.
  rows.push({g,a,q,z,mask,w:120/(q===1?1:q-1)});
 }
 const key=r=>r.mask.map(Number).join("");
 const dedup=rs=>[...new Map(rs.map(r=>[key(r),r])).values()];
 const unique=dedup(rows),incl=(a,b)=>a.mask.every((v,i)=>!v||b.mask[i]);
 const heavy=unique.filter(a=>rows.reduce((sum,b)=>sum+(incl(a,b)?b.w:0),0)>240);
 const max=heavy.filter(a=>!heavy.some(b=>a!==b&&incl(a,b)));
 const light=rows.filter(a=>!max.some(b=>incl(a,b)));
 for(let i=0;i<ph;i++){
  let LA=dedup(light.filter(a=>a.mask[i]));
  let mins=LA.filter(a=>!LA.some(b=>a!==b&&incl(b,a)));
  let w=light.reduce((sum,a)=>sum+(a.mask[i]?a.w:0),0);
  if(w>240*mins.length)throw Error("light");
  points++;
 }
 let M=divs[rand(divs.length)],a=U[rand(ph)]%M,B=U.filter(x=>x%M===a);
 let fM=new Set(U.map(x=>x%M)).size;
 for(const row of rows){
  let core=B.filter(x=>x%row.g===row.a).length;
  let full=B.filter(x=>x%row.g===row.a&&x%row.q===row.z).length;
  if(full*(row.q===1?1:row.q-1)>fM*core)throw Error("screen");
  ratios++;
 }
 tests++;
}
console.log({tests,points,ratios});
```

The integer replay clears the reciprocal-weight denominators and returns the displayed counts.
