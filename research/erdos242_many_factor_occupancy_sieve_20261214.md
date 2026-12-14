# Many-factor occupancy strengthens the growing Erdős–Straus sieve

**Unconditional bound for a prescribed bank.** Write L=log log X. Among primes p≤X, p≡1 mod 4, test the first denominators (p+q)/4 for primes q≡3 mod 4. With q≤(log X)^(2/3), for every fixed κ<1/3 the number failing every row is at most
```
X exp(−(log X)^κ)
```
for sufficiently large X depending on κ. On the smaller bank q≤exp(L/log L) of the [opposite-pair occupancy sieve](https://github.com/eliottcassidy2000/math/commit/92437db63bff3571aba255076fd7d9b25cbb140d), testing any fixed t≥3 factors gives an upper bound X exp(−(1/(2(t−1)!)+o(1)) L^t log L). Both results count misses of named denominators, not actual unrestricted exceptions.

## Occupancy hypergraph: opposite divisors need not both be single primes

At port q put n=q−1. On the n nonzero residue buckets, a t-element set is an edge when its elements can be ordered a₁,…,a_(t−1),b with product(a_i)=−b. If all these buckets hold prime factors of x=(p+q)/4, then the selected primes are distinct, their product over the first t−1 is a divisor of x, and the last is its opposite modulo q. This is a row certificate. It uses only the antipodal exit, not the moved side target.

For t≥3 there are
```
|E_t| = n^(t−1)/(t−1)! · (1 + O(t²/n))
```
edges uniformly when t²=o(n). Choose the t−1 ordered input residues freely and determine b. Repeats among those inputs remove O(t² n^(t−2)) assignments. If b=±a_i, the other t−2 inputs have a prescribed product, costing O(t n^(t−2)) more. Two distinct singleton designations in one edge would have squares equal, since the total product equals minus the singleton square; distinct singleton candidates would be opposite. Discarding the b=−a_i assignments thus makes the division by (t−1)! unambiguous, and the unrestricted ordered count gives the matching upper bound.

One also has a **factorial codegree bound**. For a fixed set of s specified buckets, 1≤s<t, there are at most
```
t n^(t−s−1)/(t−s)!
```
edges through it. If the distinguished singleton is specified there are s choices, and each completion is counted (t−s)! times by ordering the unknown input residues and determining the last. If it is not specified, order the other unknowns and determine the singleton; the multiplicity is (t−s−1)!. Adding gives the displayed bound, even if an edge has several possible singletons.

With independent occupied buckets of probabilities at most A/n, let μ be the expected edge count and Δ the sum of simultaneous edge probabilities over distinct intersecting ordered pairs. Conditioning on occupancy of the first edge and using that bound gives
```
Δ/μ ≤ (t/n) Σ_(j=1 to t−1) binom(t,j) A^j / j!
     ≤ (t/n) exp(2 sqrt(t A)).
```
Indeed binom(t,j)≤t^j/j!, and Σ u^j/(j!)²≤exp(2 sqrt(u)) by bounding its diagonal by the full square of Σ sqrt(u)^j/j!. [Janson's inequality](https://doi.org/10.1002/rsa.3240010209) now gives probability at most exp(−μ+Δ/2). Distinct ports are independent *after the Poissonization step below*, so the bound multiplies across them.

## From integers to bucket counts

Use the whole-configuration truncation and multiplicative Poisson comparison of the [pair proof](https://github.com/eliottcassidy2000/math/blob/92437db63bff3571aba255076fd7d9b25cbb140d/research/ramanujan_erdos242_growing_opposite_pair_occupancy_sieve_20261214.md). In detail, if k is the number of selected ports, J=ceil(100kL), z=X^(1/(100J)), and Y<w<z, sample primes w<l≤z and mark q when p≡−q mod l. There is at most one chosen q per probe. Specifying ≤3J+1 marks costs O(1/X) per CRT count; the even Bonferroni bound on the unchosen marks, plus a cutoff on total hits, compares the probability of **any** property to its independent categorical version with additive error exp(−Ω(kL))+X^(−0.9), as long as expected total hits ≤2kL. Give each probe/port pair an independent Poisson count of mean 1/(l−k); conditioning at each probe on at most one total mark is exactly categorical and costs exp(O(k²/w)) multiplicatively. Before conditioning, counts in distinct port/residue buckets are independent. A bucket mean is uniformly
```
(1+o(1)) (log log z − log log w)/(q−1)
```
by Siegel–Walfisz and partial summation, provided Y≤(log w)^B for fixed B and the numerator here is a positive fixed-order multiple of L. Errors summed from w onward are negligible since the Siegel–Walfisz log exponent can be taken larger than B. These reductions test all integers for the occupancy event, yielding an upper bound on the desired prime set. Inputs p≤sqrt(X) can be discarded at negligible cost, so selected q never divides p. The actual occupancy probability is bounded by the Poisson model upper bound times 1+o(1), plus the displayed additive errors.

## Larger bank: t of order L

Fix a small ε>0 and put γ=1/3−ε. Take
```
Y = exp(2L/3),   exp((2/3−3ε/2)L) < q ≤ Y,   q≡3 mod 4,
w = exp(exp(ε L)),   t=floor(γL).
```
Then log k=(2/3+o(1))L, so log log z=(1/3+o(1))L, and the bucket means are (γ+o(1))L/n. Occupancies have the same first-order probabilities, uniformly. With A=(γ+o(1))L, the exponent 2sqrt(t A) equals (2/3−2ε+o(1))L, strictly below log n. Hence Δ=o(μ) uniformly. The prime harmonic sum across this fixed power window of Y tends to a positive constant. Consequently Stirling's formula gives
```
log(Σ_q μ_q) = (γ+o(1))L,
```
using |E_t| above and (γL)^t/(t−1)!. The loss from raising 1+o(1) to the tth power is exp(o(L)), harmless for this rate. The CRT and truncation errors are negligible on the resulting exp(−exp((γ+o(1))L)) scale. Choose ε with κ<γ to obtain the claim.

## Original smaller bank: every fixed t

Keep the original probe cutoffs and use ports L^t<q≤exp(L/log L). Bucket means are (1+o(1)) L/n. For fixed t, directly summing the codegree terms gives Δ/μ=O_t(L^(t−1)/n)=o(1); do not use the exponential relaxation in this range. Summing μ_q yields (1/(2(t−1)!)+o(1)) L^t log L by the harmonic prime sum in the progression 3 mod 4, with the same negligible errors. In particular t=3 already replaces the pair proof's L² log L by L³ log L with the same leading coefficient 1/4.

The structural move is the one in the [conflict-graph polynomial archive](https://github.com/eliottcassidy2000/math/blob/78069e5df131424dc67258885ced4192647b27cb/05-knowledge/results/Gn_independence_poly_s170.out): preserve which reads intersect, rather than replace them by their aggregate collision count. Here the relation determines one unknown input, and ordering the other unknowns produces the factorial saving. The computation below checks these combinatorial counts, not the asymptotic number theory.

```js
function primes(n){let a=[];for(let x=2;x<=n;x++){let k=2;while(k*k<=x&&x%k)k++;if(k*k>x)a.push(x);}return a;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function fact(t){let f=1;while(t>1)f*=t--;return f;}
for(const [q,k] of [[7,3],[11,3],[23,3],[47,3],[11,4],[23,4],[47,4],[13,5],[31,5]]){
 const V=new Set(),n=q-1,A=[];
 function walk(x,p){
  if(A.length===k-1){
   const b=q-p;if(A.includes(b))return;
   V.add([...A,b].sort((u,v)=>u-v).join(','));
   return;
  }
  for(let a=x;a<q;a++){A.push(a);walk(a+1,p*a%q);A.pop();}
 }
 walk(1,1);
 const D=new Map();
 for(const edge of V){
  const E=edge.split(',').map(Number);
  for(let m=1;m<(1<<k)-1;m++){const S=E.filter((_,j)=>m>>j&1),s=S.length,id=S.join(',');D.set(id,(D.get(id)||0)+1);
   if(D.get(id)>k*n**(k-s-1)/fact(k-s))throw Error([q,k,id,D.get(id)]);
  }
 }
 if(V.size>n**(k-1)/fact(k-1)||V.size<(n**(k-1)-2*k*k*n**(k-2))/fact(k-1))throw Error([q,k,V.size]);
 console.log([q,k,V.size]);
}

```
