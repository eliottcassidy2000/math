# Typical shallow cells on actual primes are tall: sparse cooling via a span budget

**Unconditional bulk statement, not a statement at the prime-3 wall.** Write L=log X and ℓ=log log X. For fixed β,κ≥0 with γ=β+κ log 2<1, let B=floor(L^β) and let r be any named depth with 0≤r≤κℓ+O(1). A cell starting at a prime p in [X,2X] is the depth-r absolute-difference apex on the next r+1 consecutive half-gaps. Then
```
# {p in [X,2X] prime : depth-r height at p ≤ B}
     ≪ (X/L) (log ℓ)/ℓ.
```
The bound is uniform in a single nominated r over the stated range. In particular for β=0 the proportion of hot cells (height >1) tends to one even at depth floor(κ log log X) for every fixed κ<1/log 2. For any such κ, a finite binary row at a fixed absolute depth is not a template for the infinite bulk. Neither this result nor the known short finite certificates constrain the exceptional anchored diagonal directly.

The input comes from [Ramanujan’s early-flat rarity](https://github.com/eliottcassidy2000/math/blob/8b67220d93c0108dc37ed6ab01e854f5b4a9a393/research/ramanujan_gilbreath_long_early_flat_prime_packets_large_sieve.md). Replace the constant row by a freely placed mask of low cells; pay inversion only there; on the unmarked sites spend a single physical span budget, without any uniform cap on individual gaps. This supplies a typical-point statement not obtained by merely counting constant rows.

## 1. Mark constraints by their right endpoints

In a positive half-gap word of length n and total sum ≤S, choose s of its n−r depth-r cells and require heights in [0,B]. Each cell names the last top entry of its interval; the s addresses are distinct. Supply the other q=n−s positive top entries in order. They have sum ≤S, giving binom(S,q) lists. Visit the original word from left to right. At a marked address, the preceding gaps are already known, so the new depth-r height is a composition of r maps u↦|u−a| of the new gap. For each of B+1 allowed heights there are at most 2^r inverse choices. Therefore the number of words satisfying the named tests is at most
```
binom(S,n−s) ((B+1)2^r)^s.
```
No distinct branches, uniformity, or statistical assumptions are required, and the cap is a bound on the total sum, not on every entry. An unspecified choice of s low cells costs an extra binom(n−r,s)≤2^n. If there are more than s, some mask of s still works.

The same reasoning permits unequal height menus or several different depths with distinct right endpoints, with the factor at site j equal to its menu size times 2 to its depth. If two tests end at the same top position, they are not two independent inverse choices; this is why the endpoint address is part of the theorem.

## 2. Uniform cost of the prime positions

A word fixes a tuple of u=n+1 distinct prime offsets in [0,2S]. For each p in the sieve range set ν(p) equal to its number of occupied classes. Use [Montgomery–Vaughan, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) with sieve denominator at sqrt(X), retaining only the primes z<p≤Y, z=max(u³,ℓ⁵), Y=X^(1/(32u)). We use n either ceil(ℓ³) or floor(L^α) for fixed 0<α<1, and S bounded by a fixed power of L. Each candidate translated prime exceeds Y. In the product of weights ν(p)/(p−ν(p)), the probability that p divides the squarefree modulus under normalized weights is ν(p)/p. Expected log modulus is ≤u sum_{p≤Y}(log p)/p≤2u log Y=L/16 for large X, so at least half the mass survives the cutoff at sqrt(X).

Every collision at p divides a nonzero offset difference ≤2S. The total weighted defect satisfies
```
Σ_(z<p≤Y) (u−ν(p))/p ≤ binom(u,2) log(2S)/(z log z)=o(1).
```
This is uniform in the tuple, since each colliding pair contributes at most that number of primes, each with reciprocal ≤1/z. The log of the unrestricted product is at least u Σ_(z<p≤Y) 1/p−o(1). By the prime reciprocal sum, the retained sieve denominator has log at least
```
u (ℓ−log u−log log z−O(1)).
```
Consequently each tuple has at most X·exp of the negative of this bound, up to an absolute constant. We overcount prime translates by dropping consecutiveness **after** fixing the full tuple, not by selecting an arbitrary prime subsequence as a substitute for the original word.

## 3. Eliminate the individual gap cap and convert packets to cells

Take n=ceil(ℓ³), S=ceil(n L ℓ²). Sum the physical spans of the n-gap consecutive blocks over all starts in [X,2X]. Each raw gap is used at most n times. For sufficiently large X all these blocks end below 3X by the prime number theorem. The total span is at most 2Xn, so the starts with divided span above S number O(X/(Lℓ²)). The remaining shape count for s marked sites has log at most
```
(n−s) (ℓ+2 log ℓ) + s γℓ + O(n),
```
using binom(S,q)≤(eS/q)^q and q log(en/q)=O(n). Here log u=3 log ℓ+o(1) and log log z=o(log ℓ). Set s=ceil(8 n log ℓ/((1−γ)ℓ)), which is eventually smaller than n−r. After multiplication by the uniform prime tuple bound, the number of starts with a short span and at least s low cells is at most X exp(−n log ℓ) for sufficiently large X. Thus aside from O(X/(Lℓ²)) exceptional starts, each window contributes fewer than s low cells.

Each actual depth-r cell with start prime in [X,2X] occurs in n−r such windows unless its start is in the first n prime indices of that interval; the latter contribute at most n to the final cell count. Double count the cell-window incidences and divide by n−r. The exceptions contribute O(X/(Lℓ²)), and the regular windows contribute O((X/L)(log ℓ)/ℓ). This proves the theorem.

A second scale: take n=floor(L^α), S=ceil(nL^(1+ε)), s=ceil(θ(n−r)), with 0<α<1, fixed 0<θ≤1 and ε>0. The same calculation gives at most
```
X · exp(−[θ(1+ε−β−κ log 2)−α−ε−o(1)] nℓ)
```
in-span starts having at least θ(n−r) low cells. An additional O(X/L^(1+ε)) starts may violate the span cap. This is nontrivial when the bracket is positive; the exponential statement applies only in the span cap.

## Archived mechanisms and verification

- [March prime-quasicrystal constellation atlas](https://github.com/eliottcassidy2000/math/blob/33be08c15c095050cba1b5268bd27216b8b8928e/05-knowledge/results/quasicrystal_tools_s116k.out) distinguishes explicit translated positions from a chord heuristic. Here we keep the whole tuple and use a rigorous sieve, not its frequency fit.
- [July’s higher-interaction defect complex](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-2248-higher-interaction-defect-complex-and-tropical-trace-spectrum.md) separates masks of joint lost information from pair statistics. Here the mask may be arbitrary, provided the inverse sites have distinct right endpoints.
- [October’s endpoint-layer debt cones](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/05-knowledge/results/debtcones_20261020_endpoint_layers_zero_heavy_cones_annulus_idoneal.md) assign charges to boundary addresses. Here the unmarked endpoints share a physical budget and the marked ones have bounded inverse branching, two noninterchangeable costs.

Independent exact small replay enumerates 5,720 finite words and checks 3,708 choices of depth, height threshold, span cap, and mask. It checks the combinatorial lemma only, not analytic asymptotics. The result complements the five-million finite shallow certificate and the fixed-origin / fixed-terminal-band work: neither an endpoint placement result nor proof of Gilbreath follows from this distribution theorem.

```js
const choose=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r;};
function replay(){
let cases=0,words=0,maxRatio=0;
for(let n=2;n<=6;n++)for(let S=n;S<=12;S++){
 const rows=Array.from({length:n},(_,r)=>[new Uint32Array(1<<(n-r)),new Uint32Array(1<<(n-r))]);
 function visit(w,rem){
  if(w.length===n){words++;let q=w;for(let r=0;r<n;r++){
    for(let k=0;k<=1;k++){let s=q.reduce((v,x,i)=>v+(x<=k?(1<<i):0),0);rows[r][k][s]++;}
    q=q.slice(1).map((x,i)=>Math.abs(x-q[i]));
   }return;
  }
  for(let x=1;x<=rem-n+w.length+1;x++)visit(w.concat(x),rem-x);
 }
 visit([],S);
 for(let r=0;r<n;r++)for(let k=0;k<=1;k++){
  const z=rows[r][k];for(let b=0;b<n-r;b++)for(let m=0;m<z.length;m++)if(!(m&(1<<b)))z[m]+=z[m+(1<<b)];
  for(let m=0;m<z.length;m++){let s=m.toString(2).replace(/0/g,"").length,c=n-s;
   const B=choose(S,c)*(BigInt(k+1)*(1n<<BigInt(r)))**BigInt(s);
   if(BigInt(z[m])>B)throw Error([n,S,r,k,m,z[m],String(B)]);
   maxRatio=Math.max(maxRatio,z[m]/Number(B));cases++;
  }
 }
}
return {cases,words,maxRatio};
}
console.log(replay());
```
