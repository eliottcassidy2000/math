# Exact rank for forgetting eigenvalues by powering: a prime hitting number

**Scope:** an exact algebraic observation theorem for nonzero eigenvalues. It addresses the local recovery question in the [Deligne companion program](https://github.com/eliottcassidy2000/each-problem/blob/25220b43fc50b547a26822fe87f4dff643e5f2e7/deligne-companions/marked-frobenius-density.md), not existence or descent of a coefficient object. It complements the [finite heat-trace obstruction](https://github.com/eliottcassidy2000/math/blob/3ec394987b7792d34044c956b50bf80dda1f88d9/05-knowledge/results/ramanujan_selberg_heat_moment_sharp_chebyshev_blind_spot_20261212.md) by replacing additive observations with exact powered characteristic polynomials.

[Hadamard’s parallel derivation](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e) gives the same sharp local threshold. Here we also replay finite composite banks and write the infinite-degree formulation explicitly. The [geometric stratum calculation](https://github.com/eliottcassidy2000/math/commit/c504bf3efe51dd86b6d12121794ea50b191d9b3d) then computes this threshold for actual finite-field degree sets.

Let D be a nonempty set of positive integers. For each d write P(d) for its prime divisors. Let τ be the minimum size of a set of primes meeting every P(d), with τ=∞ if there is no finite set. The observations on a multiset A of r nonzero complex numbers are the entire powered multisets A^(d)={a^d:a∈A}, for every d∈D. Repetitions are counted; eigenvalues need not be labeled across different d.

**Exact threshold.** For finite τ, the minimum ambiguous rank is 2^(τ−1). If the original determinant (product of all r eigenvalues) is also given, it is max(2,2^(τ−1)). If τ=∞, every finite rank is determined. The statements also hold for nonzero elements of an algebraically closed field of characteristic zero.

## Lower bound for a finite family

Put L=lcm(D). If two multisets give the same observations, take their signed difference and split it into multiplicative cosets of μ_L. Distinct cosets cannot have a common d-powered value, because equality of two such values would make their ratio a dth root of unity. In a coset with a nonzero difference, choose a representative and use CRT to label μ_L by the product of its prime-power factors. The signed difference is an integral array w with nonzero entries.

For each d, zero pushforward under a↦a^d implies the coarser marginal obtained by summing out *all* coordinates in P(d) is zero. Indeed the exact fibers are cosets of μ_d, each contained in a fiber of that coarser quotient. For any set J of fewer than τ prime coordinates, J fails to meet some P(d). Its marginal is thus a further sum of a zero marginal, so vanishes.

**Trade bound.** If a nonzero integer array has zero marginals on all coordinate sets of size less than t, then its ℓ¹ norm is ≥2^t. For t=0 this follows from integrality. For t>0 the total sum is zero, so a nonzero array has at least two distinct supported cells; choose a coordinate in which they differ. Each of the corresponding nonzero slices has zero marginals on sets of size less than t−1: use the original marginal that retains the slicing coordinate. Induction on t bounds the norm of each slice by 2^(t−1). This is the usual minimum-volume trade mechanism, here in a product of prime-power alphabets; compare [Ghorbani et al.](https://arxiv.org/abs/1810.02296).

Each coset has signed mass zero, so a nonzero array needs at least 2^(τ−1) positive entries counted with multiplicity. A rank-one multiset is also known from its determinant, giving the second lower bound.

## Sharp ambiguity and determinant

Choose a hitting set of τ distinct primes. In the μ_p coordinate for each selected prime choose either 1 or a primitive pth root. Product gives 2^τ distinct roots. Split by parity of the choices. For any d∈D, toggle a coordinate whose prime divides d; this exchanges the two packets without changing the dth power. Each packet has size 2^(τ−1). When τ≥2 the determinant agrees because each coordinate takes its nontrivial value an equal number of times on the two sides. Scaling both packets by a common scalar can prescribe any nonzero determinant. For τ=1, with prescribed determinant the rank-two packets {1,1} and {ζ,ζ⁻¹} for a prime dividing every d do the same job, again up to common scaling. Adding the same extra eigenvalues makes ambiguity persist at every higher rank.

For example, powers 2 and 3 do not determine rank two even with determinant: for ζ₆, use exponent sets {0,1} and {3,4}. The second- and third-power polynomials match, and the determinants are both ζ₆.

## Infinite families and the residue-degree test

For a possibly infinite family, if every finite subfamily has a hitting set of ≤k primes, so does the full family. Induct on k. Pick one nonempty P(d₀), which is finite. Some p∈P(d₀) can be included in a size-≤k hitting set for every finite subfamily; otherwise a finite union of obstructions for the possible p, together with d₀, contradicts the hypothesis. Delete all sets containing that p, apply induction with k−1, then restore p. An empty P(1) gives immediate recovery and is excluded in the induction. Therefore a finite subfamily suffices for the lower bound at any fixed rank; the same parity construction works on the full family whenever there is a finite hitting set.

For prescribed residue degrees in a geometric comparison, this replaces cofinite degree availability **for the local polynomial recovery step, assuming the powered comparisons are already established**. For example floor(log₂ r)+2 pairwise coprime degrees >1 suffice, but pairwise coprimality is not needed: any requested degree bank with the same prime hitting number has the same worst-case bound. If every available degree is even, no amount of that data implies general recovery. This is distinct from producing the comparison at singular points or proving that a pullback descends. Nor is the ambiguity asserted to arise from any fixed geometric fiber, purity hypothesis, or rational coefficient field.

## Exact replay

46 subsets of degrees 2 through 8 with lcm at most 30, including composites and mixtures, were checked by enumerating sorted multisets of roots of unity. This enumerated 55,823 multisets across the determinant and unmarked tests. The proof above has no such cutoffs.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const isPrime=p=>p>1&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(q=>p%q===0);
function tau(L,D) {
 const P=Array.from({length:L+1},(_,i)=>i).filter(p=>L%p===0&&isPrime(p));
 let t=P.length;
 for(let S=1;S<1<<P.length;S++){
  const A=P.filter((p,j)=>S>>j&1);
  if(D.every(d=>A.some(p=>d%p===0)))t=Math.min(t,A.length);
 }
 return t;
}
function sig(a,D,L,det){
 const s=D.map(d=>a.map(x=>d*x%L).sort((a,b)=>a-b).join(',')).join(';');
 return det?s+':'+a.reduce((x,y)=>(x+y)%L,0):s;
}
let arrays=0;
function ambigu(L,D,r,det) {
 const seen=new Set(),a=[];
 function f(j) {
  if(a.length===r){
   arrays++; const s=sig(a,D,L,det);
   if(seen.has(s))return true;
   seen.add(s);return false;
  }
  for(let i=j;i<L;i++){a.push(i);if(f(i))return true;a.pop();}
  return false;
 }
 return f(0);
}
const counts={};
for(let mask=1;mask<1<<7;mask++){
 const D=Array.from({length:7},(_,i)=>i+2).filter((d,i)=>mask>>i&1),L=D.reduce(lcm,1);
 if(L>30)continue;
 const t=tau(L,D);counts[t]=(counts[t]||0)+1;
 for(const det of [false,true]){
  const goal=det?Math.max(2,2**(t-1)):2**(t-1);
  for(let r=1;r<=goal;r++)if(ambigu(L,D,r,det)!==(r===goal))throw Error(JSON.stringify([D,r,t,det]));
 }
}
console.log({counts,arrays});

```
