# Erdős #25: full private coverage with persistent signed variance

**Proved, restricted criterion.** The signed private covariance in [the crossing-core theorem](erdos25_crossing_core_signed_overlap_erdos_20261211.md) need not become small. It suffices for the normalized hit count to have bounded second moment and for its deviations to disappear when projected onto each fixed finite set of residue coordinates. The same physical counting argument also permits a mixture of core and private carrier charts, rather than choosing one side globally. Neither claim proves unrestricted Erdős #25.

## 1. Coverage from escaping covariance

On a fixed CRT cell of the crossing-core theorem, write \(H\) for its private union. Choose any sequence of finite nonnegative weighted row counts \(S_j=\sum_q w_{j,q}1_{F_q\bmod q}\), and normalize \(f_j=S_j/\int S_j\) (mean positive). Suppose
\[
 \int f_j^2\le C,\qquad
 \|{\bf E}(f_j\mid x\bmod M)-1\|_{1}\longrightarrow0
 \quad\text{for every fixed private modulus }M.
\]
For the second condition use the exact row projection
\[
 {\bf E}(1_{F_q\bmod q}\mid x=u\bmod M)
 =\frac{(q,M)}q\#\{b\in F_q:b\equiv u\bmod(q,M)\}.
\]
In particular it holds exactly when all packet primes escape every fixed finite set.

Then \(H\) is Haar-full. In fact, let \(B\) be the complement of the finite list installed so far, of measure \(\epsilon\), and pick a packet whose projection error on the actual period of \(B\) is at most \(\eta\epsilon\). Thus \(\int_B f_j\ge(1-\eta)\epsilon\). By Cauchy–Schwarz the new packet covers at least \((1-\eta)^2\epsilon^2/C\) of \(B\). Iteration gives a missed Haar proportion at most \(1/(1+k(1-\eta)^2/C)\) after \(k\) such selections. Any finite packet uses finitely many original rule witnesses, so arbitrary finite activation delays only change a finite initial segment. The packet rule is an arithmetic finite-prefix certificate, not a uniform rate in the physical cutoff \(X\).

If one additionally has \(\int_B f_j^2\le C\epsilon\) for the chosen packet, the proportion left falls geometrically by factor at most \(1-(1-\eta)^2/C\). This refinement is automatic with \(\eta=0\) when all new packet primes avoid the installed period. Large overlap *inside* a packet is allowed.

## 2. One mark per modulus, no vanishing-variance prefix

Reserve a sparse increasing sequence of distinct odd gate primes \(\ell_j\) with finite reciprocal sum. Block \(j\) uses distinct fresh non-gate primes \(p\), one modulus \(\ell_jp\) and one mark per prime. The mark has residue zero at \(p\); its residue at \(\ell_j\) belongs to a set of size \(h_j=(\ell_j-1)/2\). Assign \(1/p\) weights greedily to the least-loaded allowed class. Make each finite block have \(W_j=\sum_p1/p\ge\ell_j\) and \(R_j=W_j/\ell_j\ge4\sum_{i<j}R_i\), possible by divergence of prime reciprocals after removing the reserved and previously used primes. Both the gates and fresh-prime minima can tend to infinity, and prime supports of distinct blocks are disjoint.

Conditional on the gate residue, the hit count is a sum of independent Bernoulli variables with mean \(w_t=\sum_{p\text{ assigned to }t}1/p\), zero outside the allowed gate. The nonzero loads differ by at most 1. Thus
\[
 {\bf E}S_j^2\le R_j+\max_t w_t\,R_j
 \le 2R_j+(\ell_j/h_j)R_j^2\le5R_j^2.
\]
Section 1 gives Haar-fullness, with geometric packet contraction: the union of whole blocks misses at most \((4/5)^k\). This conclusion allows any finite activation clocks.

In contrast, for **every** row prefix past the first complete block, the normalized variance of its unweighted count is at least \(16/41\). For any part of any block, Cauchy–Schwarz on the gate gives gate-conditional-mean variance at least \((\ell_j/h_j-1)R^2\ge R^2\), with \(R\) now that part's expectation. Blocks are independent. If \(A\) is the mean from complete blocks and \(x\) is the mean in the current partial block, the last complete block has mean at least \(4A/5\). Hence the normalized variance is at least \(((4A/5)^2+x^2)/(A+x)^2\ge16/41\). The diagonal bound is \(O(R)\) in total, so the signed off-diagonal condition fails along **every** divergent subsequence of these prefixes. The obstruction is spectral location, not just crude absolute values in the variance bound.

## 3. Coverage on either side of the cut

The natural-density conclusion of the crossing-core theorem also holds if, for every \(\epsilon>0\), all rows not assigned to legal carriers of total \(\sum 1/e\le\epsilon\) can be partitioned into finitely many subfamilies. In each subfamily one may choose its own coprime core/private split, and apply the finite-core criterion there (with the new coverage test as an option). In fact each retained subfamily is approximable by finite original witness lists in upper natural density and in Haar mass. Take a union of the witness lists and add the separate error bounds and the same legal physical carrier charge. No independence between subfamilies is necessary.

Example: partition the primes outside 2 and 3 into disjoint sets \(P,Q\) both of divergent reciprocal sum. Keep the **designated** core moduli \(2\) and \(q\in Q\), and private moduli \(p\in P\) and \(3\). Take the two row families \((0\bmod2,\ 0\bmod p)\) and \((0\bmod q,\ 0\bmod3)\). A cheap cut leaving finitely many designated cores cannot use divisors of the core alone, since it would have to pay \(1\) or a divergent tail \(\sum_{q\in Q}1/q\). The same is true with the roles globally reversed, from \(P\). Keep the first bank as written and swap only the second bank. Both remaining private tests are independent with divergent harmonic mass. The activated union has natural density exactly \(2/3\), the width of the even integers or multiples of 3, for arbitrary finite delays. The argument does not promote arbitrary small Haar sets to legal carriers.

## Exact finite replay

The replay checks 705 conditional CRT projections, 17 ordered second-moment terms, the gate lower bound on the raw second moment, and the coverage bound using direct residue enumeration. The theorem, not the replay, handles growing banks and arbitrary activation.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a*b/gcd(a,b);
const blocks=[[3,[5,7,11]],[13,[17,19]],[23,[29,31]]];
let projected=0, pairs=0, empty=0;
for(const [l,P] of blocks){
 const h=(l-1)/2;
 const rows=P.map((p,i)=>[l*p,i%h]); // one CRT mark per product
 const D=rows.reduce((d,[q])=>lcm(d,q),1);
 const S=rows.reduce((s,[q])=>s+D/q,0);
 for(const M of [2,3,4,5,7,11,13,17,23,35,46,69]){
  const K=lcm(M,D), base=K/M;
  for(let u=0;u<M;u++){
   let count=0, target=0;
   for(let x=u;x<K;x+=M)for(const [q,a] of rows)count+=Number(x%q===a);
   for(const [q,a] of rows){const g=gcd(q,M); if(u%g===a%g)target+=base*g/q;}
   if(count!==target)throw Error("projection");
   if(gcd(M,D)===1&&count*D!==base*S)throw Error("invisible");
   projected++;
  }
 }
 let occ=0, sq=0;
 for(let x=0;x<D;x++){
  const n=rows.reduce((t,[q,a])=>t+Number(x%q===a),0);
  if(n)occ++; sq+=n*n;
 }
 const pair=rows.reduce((t,[q,a])=>t+rows.reduce((v,[r,b])=>{
  const g=gcd(q,r); pairs++; return v+((a-b)%g===0?D/lcm(q,r):0);
 },0),0);
 if(pair!==sq || h*D*sq<l*S*S || occ*sq<S*S)throw Error("energy");
 if(occ*l>h*D)throw Error("gate");
 empty+=D-occ;
}
console.log({projected,pairs,empty});
```

Output: `{projected:705,pairs:17,empty:25790}`.
