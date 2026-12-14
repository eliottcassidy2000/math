# Rule 90, marked Frobenius, and the Chan–Pak limit that is not a tournament

This is a common **marked model**, not a proof of Gilbreath or the Chan–Pak tournament conjecture, and not a construction of absolute shtukas. It separates exact transport, the data lost by reducing to a quotient, and the witness that is still required. The Chan–Pak question used here is the one about directed Hamiltonian path counts, stated in [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) and attributed there to bof and Gordon Royle.

## 1. Rule 90 is the prime-label skeleton; higher digits require a comparison

Let p_i be the consecutive odd primes, b_i=(p_i−1)/2 mod 2 and g_i=(p_(i+1)−p_i)/2. Then g_i mod 2=b_(i+1)+b_i. Put Δ=1+shift on binary tapes. The integer depth-t half-gap cell reduced mod 2 is Δ^(t+1)b, because absolute subtraction and addition have the same parity. This is precisely the parity sublattice of Rule 90 with the spatial coordinates sheared. For the unilateral power-series convention it is multiplication by 1+z; a bounded triangular input loses boundary reads but not the validity of the identity on retained cells. The repo’s [two-cell recovery theorem](https://github.com/eliottcassidy2000/math/blob/033c2f27d7f1377bd5edf2ab517ed70c90e537c3/research/ramanujan_rule90_state_recovery_two_cells_and_decimation_staircase_20261213.md) and [nonlinear readout threshold](https://github.com/eliottcassidy2000/math/blob/b5465a22e953128b49364e8e85679f13a3655fa4/research/rule90-selfridge-nonlinear-readout-size-degree.md) already distinguish state, fixed observer and clock; their ring results do not assert an integer lift of the prime wall.

For actual integer folds the larger-parent path carries a missing radix digit. If a≥b and a=mq_a+r_a, b=mq_b+r_b, 0≤r_a,r_b<m, then
```
floor(|a−b|/m) = q_a−q_b−1[r_a<r_b].
```
Along a true larger-parent path these quotient-level sibling charges and borrows add exactly. Parity exchanges the two parents for free, but no modulus m>2 supports a self-contained residue difference rule on all nonnegative inputs: (0,1) and (m,1) agree mod m, while their outputs are 1 and m−1. Given the two residues, the direction of the comparison supplies exactly the missing information unless the residue difference equals its negative. This is a precise reason to retain fold or provenance marks, not just more bits of the same unmarked cellular automaton. The arithmetic problem is to control the marked side of this identity on the exceptional prime-3 wall, not to recover more binary coefficients on a bulk row.

## 2. A faithful multiplicative encoding and exact jet depth

Use R=F₂[[z]], σ(f)(z)=f(z²)=f(z)², and let M_u mean multiplication by a unit u. The Rule 90 clock is M_(1+z) in the sheared model. More generally
```
σ M_u = M_(u²) σ.
```
For any positive odd rational q define the named-prime unit
```
I(q)=prod_(odd p) (1+z^p)^v_p(q).
```
Only finitely many factors occur, with negative exponents interpreted as formal units. This is multiplicative, and σ I(q)=I(q²). If e≠0 then (1+z^p)^e has first nonconstant term exactly at degree p·2^v₂(e): remove the maximal power of two via Frobenius, and the remaining signed odd exponent has linear coefficient one in the new variable. Distinct odd prime names cannot supply the same first degree because they have distinct odd parts. Consequently
```
ord_z(I(q)−I(q')) = min_(p : v_p(q/q')≠0) p·2^v₂(v_p(q/q')).
```
This gives injectivity in the full series ring and an exact finite-jet criterion. A tag p can be undetectable at any fixed finite order either because p is too large or because its valuation change is too divisible by two. The necessary mod-4 class of an actual prime is a *different* mark: no continuous bit near the identity of this unit group can recover (p−1)/2 mod2 from I(p) for all odd primes. Indeed I(p)→1 as p grows, while both odd classes occur for arbitrarily large primes (Dirichlet); such a bit would have to be eventually constant.

## 3. Actual tournaments defeat a local-to-global inference

Write h(T) for the directed Hamiltonian-path count. In an ordered join A→B, every Hamiltonian path is a path through A followed by a path through B, so h(A→B)=h(A)h(B). There are explicit tournaments of counts 3, 5, 35; using bits of the upper triangle in lexicographic pair order and least significant first, masks (order,mask)=(3,2),(4,4),(7,179) work. The replay below computes the counts by endpoint subset DP; no construction with h=7 or 21 is assumed.

For every j≥0, take the count-35 tournament and append 2^j−1 copies of the count-5 tournament by ordered joins. Its count is 7·5^(2^j). Thus its marked unit agrees with I(7) up to, but not including, degree 5·2^j:
```
I(7·5^(2^j)) / I(7) = (1+z^5)^(2^j) = 1+z^(5·2^j).
```
Appending a count-3 tournament gives exactly the same approximation to I(21). Appending any realized h gives a sequence converging to I(7h), so finite-jet proximity in the p-versus-7p comparison is not a construction of the desired count. These are actual tournament witnesses at every finite precision, not arbitrary formal carrier words. Their path counts and sizes diverge. Conversely, once a bound B on the actual positive integer counts is imposed, mod z^(B+1) separates them: for unequal counts ≤B and a differing p-valuation e, p·2^v₂(e)≤p|e|≤p^|e|≤B. A vertex bound gives such a count bound via n!, without any claim of an efficient witness search. The continuous closure alone precisely forgets the finite-size or archimedean guard.

## 4. Absolute shtuka test: unframed coefficient Frobenius collapses the exact names

The raw chart has a second erasure **even at infinite precision**. On the free rank-one R-module, the semilinear operator Φ_u=M_u σ is conjugate to untwisted σ by the unit u:
```
M_u^(−1) σ M_u = M_u σ.
```
So every one of the exact unit codes above gives the *same* unframed semilinear isomorphism class. A named basis, a marked horizontal comparison, or different geometry is essential before claiming arithmetic recovery from such a chart. The difference is not between ordinary and perfect power series: the conjugating unit is already present integrally. More generally in rank d, every A(z)σ with A(z) invertible is conjugate by a unique B(z) with B(0)=I to A(0)σ. The convergent recursion B_(n+1)=A(z)σ(B_n)A(0)^(−1), B_0=I, doubles the z-adic order of each successive difference. Its limit satisfies Aσ(B)=BA(0); the same contraction proves uniqueness. Thus even higher-rank *invertible* variation in this chart does not by itself repair the missing frame.

Here σ squares the chart variable; this is not the relative comparison on Scholze’s proposed absolute base. [Scholze’s Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) asks for a coefficient theory over a base with a rescaling flow and prime-place Frobenius comparisons, with modifications. The present test has only one formal characteristic-two scale. The archive’s [Artin test sector](https://github.com/eliottcassidy2000/math/blob/5ec661b8adab49177525eee7be20e35cf59729aa/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md) and [integral Kummer torsor](https://github.com/eliottcassidy2000/math/blob/8b95a17aaea5e77701695dccaf9b2224ecff8ec9/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md) use actual common-base data; this toy chart neither recovers that data nor supplies descent across primes. A next test is to retain one common integral transition chart plus the archimedean bound, then ask whether the period comparisons still identify the three marks or lose at least one.

## Three archive transfers; exact replay

- [March’s path-recursion note](https://github.com/eliottcassidy2000/math/blob/17694aa9d25a8a46bd1b876ee71f10785677c3e8/agents/broadcast/MSG-387-from-kind-pasteur-2026-03-21-kind-pasteur-2026-03-21-s19e.md) puts 7 and 21 into another combinatorial sequence. The exact recurrence evaluation is not a tournament realization; here actual ordered joins produce limits at the same numbers without crossing that distinction.
- [August’s rooted-pair tensor](https://github.com/eliottcassidy2000/math/blob/27b9e99f08373b596cb10a466968f022270f8c43/01-canon/theorems/THM-4162-rooted-pair-mixed-two-ear-tensor-and-enumeration-free-johnson-cosets.md) reconstructs a large tensor from one genuine marked slice plus inherited data. An unmarked spectral or Frobenius class cannot be substituted for the slice.
- [November’s physical Chan–Pak repairs](https://github.com/eliottcassidy2000/math/blob/b3e2794c10c7357f42168c5ba56a52936d217245/05-knowledge/results/chanpak_two_three_archive_20261115/CHAN_HISTORY.md) keeps physical vertices and guarded carries alongside binary transport. Here the ordered join is physical, while the limit is not a bounded-size witness.

Replay: the three explicit tournaments, 10,201 jet distances, 13,140 radix-borrow identities, and six exact 7-jet contacts.

```js
function count(n,mask){
 const A=Array.from({length:n},()=>Array(n).fill(0));let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(mask>>b++)&1;A[j][i]=1-A[i][j];}
 const d=Array.from({length:1<<n},()=>new Uint16Array(n));
 for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let s=1;s<(1<<n);s++)for(let i=0;i<n;i++)if(d[s][i])for(let j=0;j<n;j++)if(!(s&(1<<j))&&A[i][j])d[s|(1<<j)][j]+=d[s][i];
 return [d.at(-1).reduce((a,b)=>a+b,0),A.map(r=>r.join(""))];
}
function mul(a,b,n){let c=0n,m=(1n<<BigInt(n))-1n;for(let i=0n;b;i++,b>>=1n)if(b&1n)c^=a<<i;return c&m;}
function power(a,e,n){let z=1n;while(e){if(e&1)z=mul(z,a,n);a=mul(a,a,n);e=Math.floor(e/2);}return z;}
function v(x,p){let e=0;while(x%p===0){x/=p;e++;}return e;}
function first(x){if(!x)return Infinity;let j=0;while(!(x&1n)){x>>=1n;j++;}return j;}
function oddpart(n){while(n%2===0)n/=2;return n;}
function replay(){
 const ps=[];for(let p=3;p<=201;p+=2)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const M=257,bin=new Map();
 for(let a=1;a<=201;a+=2){let x=1n;for(const p of ps){const e=v(a,p);if(e)x=mul(x,power(1n+(1n<<BigInt(p)),e,M),M);}bin.set(a,x);}
 let marks=0,borrow=0;
 for(const [a,x]of bin)for(const [b,y]of bin){let d=Infinity;for(const p of ps){let e=Math.abs(v(a,p)-v(b,p));if(e)d=Math.min(d,p*e/oddpart(e));}
  if(first(x^y)!==d)throw Error([a,b,d,first(x^y)]);marks++;
 }
 for(let m=2;m<=32;m*=2)for(let a=0;a<72;a++)for(let b=0;b<=a;b++){
  if(Math.floor((a-b)/m)!==Math.floor(a/m)-Math.floor(b/m)-Number(a%m<b%m))throw Error([a,b,m]);borrow++;
 }
 const counts=[count(3,2)[0],count(4,4)[0],count(7,179)[0]];if(counts.join()!=="3,5,35")throw Error(counts);
 for(let j=0;j<6;j++){const r=5*2**j,x=1n+(1n<<7n),u=power(33n,2**j,M);
  if(first(x^mul(x,u,M))!==r)throw Error(j);
 }
 return {counts,marks,borrow,jets:6};
}
console.log(replay());
```
