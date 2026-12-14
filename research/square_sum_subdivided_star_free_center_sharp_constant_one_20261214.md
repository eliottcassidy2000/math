# A free center makes the induced square-sum subdivided star asymptotically optimal

Let H(r) be the least maximum positive integer label in an induced subdivided r-star, with adjacency exactly when two distinct labels sum to a square and with the center **not** fixed. Then
```
H(r) = (1 + o(1)) r².
```
The [center-two result](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md) has a sharp larger coefficient 16/9. The free-center improvement uses the [guarded-incidence approach](https://github.com/eliottcassidy2000/math/blob/d616add5c2390ae3100868bd484fe92df40547a7/research/square_sum_bipartite_subdivision_parity_scale_20261214.md) but replaces the parity split by an odd prime guard and tunes the center by the local density of a ternary quadratic form.

## 1. An almost full independent root bank

Fix arbitrarily small ε,η>0 and let δ=ε²/4. For height M² allow roots t between εM and M and centers 1≤C≤δM². The port for t has label t²−C. Two roots conflict exactly when a²+b²−z²=2C for some positive integer z≤2M.

For an odd prime p and a choice of C with 2C a nonsquare mod p, the number of such triples mod p is p(p−1): in the equivalent equation (b−z)(b+z)=2C−a², the right side never vanishes, so each a admits p−1 pairs. Choose finitely many odd primes, including a particular guard P>max(2/ε,1/η), with ∏(1−1/p) as small as desired, and impose one fixed nonsquare class for 2C at each. Write L for their product. The number of triples in [1,M]²×[1,2M] meeting all those congruences is at most
```
(M/L+1)²(2M/L+1) L² ∏(1−1/p).
```
Each such triple can account for at most one actual C. There are δM²/L+O(1) allowed centers. Averaging bounds the number of conflicting pairs for at least one C by (2/δ+o(1))M∏(1−1/p). Make the product less than δη/4, and delete at most one root per conflicting pair, losing less than ηM for large M. Excluding multiples of P loses at most M/P+O(1).

## 2. A prime-multiple gap leaves only the named contact

For each remaining root t, seek a prime q∈[Q,2Q], where Q>P is fixed before taking M large. Put h=Pq and B_t=h(2t+h). The leaf will have label C+B_t. Require 2t+h to have no prime factor at most R=ceil(4PQ/ε).

A port for root v meets this leaf only if for an integer g>0,
```
g(2v+g) = B_t.
```
Since v≥εM, for M≥2PQ we have g≤2h/ε≤R. Roughness forces g|h. For a proper divisor g of Pq, h/g≥min(P,q)>2/ε, so v=(h/g)t+(h²−g²)/(2g)>M. Thus g=h and v=t. All leaves are therefore distinct. Every B_t is divisible by P; since 2C is a nonsquare mod P, no leaf meets the center or another leaf, and no leaf can equal a port or the center. Indeed a port–leaf equality would require t²≡2C mod P, and C=t²−C is ruled out the same way. Positivity follows from the choice of δ; all leaves are at most δM²+O_{P,Q}(M), all ports at most M². No parity split is needed.

## 3. Density of roots admitting a gap

For fixed P and ε, the bad natural density among integers t not divisible by P is arbitrarily small as Q tends to infinity. Here are details of the scaled rough-gap estimate, so the extra factor P cannot hide a loss.

Fix a large y≥P and condition on t modulo the product L₀ of primes at most y, with P not dividing t. Choose one reduced class a mod L₀ for q satisfying 2t+Pq≠0 mod p at every small prime p. At P the condition is automatic; at 2 take q odd; at any other odd prime at most one reduced choice is excluded. Let B be the primes in [Q,2Q] in this one class, with size asymptotic to Q/(φ(L₀) log Q) by the fixed-modulus prime number theorem. Treat the remaining residues of t modulo the primes y<p≤R as independently uniform. A particular q in B passes with probability D=∏_{y<p≤R}(1−1/p), so the mean is |B|D and tends to infinity by Mertens' product estimate.

For distinct q,q′, the ratio of the joint probability to D² is at most ∏_{p|q−q′, p>y}(1+1/(p−2)): unequal forbidden residues give a ratio below one, and p∤P for p>y. Expand the product over squarefree d dividing q−q′ with prime factors >y, with weights a(d)=∏_{p|d}1/(p−2). For 1<d≤√Q, the fraction of q′ in B congruent to q modulo d is O(1/φ(d)), by [Montgomery–Vaughan's Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708) in the reduced CRT class mod L₀d. The implied constant can be absolute for Q sufficiently large with L₀ fixed. The total excess here is bounded by an absolute constant times ∏_{p>y}(1+1/((p−2)(p−1)))−1=O(1/y). For d>√Q the sum of the weights for each fixed distinct pair is at most Q^(−1/2)·3^ω(|q−q′|)=Q^(−1/2+o(1)), since a(d)≤2^ω(d)/d. The diagonal costs 1/(|B|D) in the normalized variance. Chebyshev now bounds the failure probability by O(1/y)+o(1) as Q grows. There are only finitely many initial CRT classes, and all probabilities are densities of finite periodic conditions. Choose y and then Q so at most ηM+O(1) additional roots in the interval fail.

## 4. Compare against the absolute lower bound

The construction supplies at least (1−ε−3η)M−O(1) arms below M², for sufficiently large M after fixing ε and η. Delete entire arms if needed. Conversely, for any center C and height H, every port needs a distinct root in (√C,√(C+H)], an interval of length at most √H. So r≤√H+1. Letting ε and η tend to zero proves the sharp asymptotic. This concerns a subdivided star; nothing here resolves the induced embedding bound for arbitrary forests.

## Exact finite replay

The fixtures check the finite-field local count and every incidence in two scales of the private-gap construction. They do not certify the asymptotic density estimate.

```js
const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const primes=Array.from({length:3500},(_,i)=>i+1).filter(isPrime);
for(const p of primes.filter(p=>p>2&&p<50))for(let c=1;c<p;c++){
 const chi=Array.from({length:p},(_,a)=>a*a%p).includes(2*c%p)?1:-1;
 let z=0;for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let d=0;d<p;d++)if((a*a+b*b-d*d-2*c)%p===0)z++;
 if(z!==p*p+p*chi)throw Error("local quadric");
}
const P=11,Q=13,eps=1/4,R=Math.ceil(4*P*Q/eps);
const gaps=primes.filter(q=>Q<=q&&q<=2*Q).map(q=>P*q), guards=primes.filter(p=>p<=R), sq=n=>n>=0&&Number.isInteger(Math.sqrt(n));
const ans=[];for(const M of [1500,2000,2500]){
 const c=1; // 2 is nonsquare mod 11; this fixture is not used for the asymptotic average.
 const A=[[c,-1]], chosen=[];
 for(let t=Math.ceil(eps*M);t<=M;t++)if(t%P){
  const h=gaps.find(h=>guards.every(p=>(2*t+h)%p));
  if(h===undefined||chosen.some(v=>sq(v*v+t*t-2*c)))continue;
  chosen.push(t);
  const j=A.length;A.push([t*t-c,0],[c+h*(2*t+h),j]);
 }
 if(new Set(A.map(a=>a[0])).size!==A.length||Math.max(...A.map(a=>a[0]))>M*M)throw Error("heights");
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(sq(A[i][0]+A[j][0])!==(A[i][1]===j))throw Error([M,i,j]);
 ans.push(chosen.length);
}
if(ans[0]!==304||ans[1]!==634||ans[2]<=ans[1])throw Error("fixture");
```
