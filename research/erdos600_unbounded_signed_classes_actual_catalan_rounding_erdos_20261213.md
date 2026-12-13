# Erdős #600 chart rounding can force arbitrarily many signed classes

**PROVED in the physical shared-width Catalan chart model**, for the sum of actual local edge losses as well as the mere count of non-tight charts. This does not establish either unrestricted #600 limit.

The [composite bridge example](https://github.com/eliottcassidy2000/abstract-structures/blob/8ed42a98c95524394f17b727f0ad070fd09df36e/abstract-concepts/catalan-composite-modulus-two-signed-classes.md) needs two opposite classes to attain the best loose-edge count on a bipartite shore. Here a triangle-free odd anchor fixes the common reference to zero, and separate CRT reads force any desired number of distinct classes, even when paying their true unequal prices. The old [rational-jump CRT ledger](https://github.com/eliottcassidy2000/math/blob/513476517759604b92c55e085b2b98a50a6466cb/01-canon/theorems/THM-2520-rational-jump-crt-dichotomy-and-delayed-owner-forcing.md) supplies the idea of making independent demands on separate primes; the graph forces those demands to appear on distinct bridges.

## The marked optimizer

Fix any integer h≥1. Choose h² distinct odd primes: one p_i for each port, and two p_ij^−,p_ij^+ for each i<j. Let Q be their product, with Q≥5 (choose p_1≥5 when h=1). Prescribe total normalized residue W=1 mod Q. Choose integer imbalances d_i by CRT. Their coefficient vectors are:
* at p_i, only coefficient d_i is 1 (others are 0);
* at p_ij^−, coefficients d_i,d_j are 1,−1 (others are 0);
* at p_ij^+, coefficients d_i,d_j are 1,1 (others are 0).

Let ℓ be the [eventual physical Catalan loss table](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) at modulus Q (center width Q−1), with an arbitrary fixed allowed page cap. It has ℓ(0)=0 and ℓ(x)>0 otherwise. Write δ=min_(x≠0) ℓ(x), M=max_x ℓ(x). Take integer s>hM/δ and s>h. Construct one anchor, a blow-up of C₅ with each part size s. For each i attach a complete bipartite block with both parts of size at least s and signed imbalance d_i, by one bridge from one fixed anchor vertex to a positive-sign vertex of that block. For a negative d_i make the negative part larger by |d_i|. This shore is connected and triangle-free.

The linear CRT mass condition Σ_i d_i τ_i=1 mod Q is solvable, since at least one coefficient is a unit at each selected prime. Set the whole anchor to zero, and in each bipartite block use the alternating residues ±τ_i. This buys a feasible loss at most hM, all on bridges. Thus any optimum has fewer than s non-tight edges (each such edge costs at least δ). Likewise an optimum for the loose-edge count has at most h<s non-tight edges.

Deleting fewer than s edges leaves each block internally connected. For the complete bipartite block, any two opposite-part vertices have the direct edge and s−1 edge-disjoint paths of length three; for the anchor the same proof works between any two adjacent parts of the cycle, hence the whole anchor remains connected. Also the anchor contains s edge-disjoint five-cycles, so at least one odd cycle stays tight. A tight edge negates the residue; the odd return forces zero since Q is odd, and tight connectivity then forces every anchor residue to zero. The other blocks alternate ±τ_i by their own tight connectivity, so no internal edge is actually loose.

Therefore every optimum has exactly the same structural description as the feasible construction. Its bridge labels τ_i satisfy the mass equation. Reducing it modulo p_i forces τ_i≡1 mod p_i, so all h bridges are loose. Reducing modulo p_ij^− and p_ij^+ forces τ_i−τ_j≡1 and τ_i+τ_j≡1, respectively in the two different prime fields. Thus no τ_i equals ±τ_j mod Q: **exactly h distinct nonzero opposite classes occur, in every optimum of either objective**. The argument needs positivity of the local losses, not constant prices or subadditivity.

Using the [central-width lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-residue-minimum-frustration.md), choose a sufficiently large total normalized width congruent to 1. All residue assignments lift within Q+1 normalized units of the common scale. With a private old center for each shore edge, triangle-freeness ensures there are no extra old shore triangles. Thus the large-width chart reference is the genuine local integer edge-loss sum. This is not a claim about optimizing unreserved center widths or arbitrary host graphs.

## Small CRT replay

```js
const pairs=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat()
const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]
const mod=(x,p)=>(x%p+p)%p
for(let h=1;h<=4;h++){
 let rows=[]
 for(let i=0;i<h;i++)rows.push([i,-1,0])
 for(const [i,j] of pairs(h))rows.push([i,j,-1],[i,j,1])
 // Read explicit CRT tuple locally: tau_i=1 at each row where i is its first port, all others 0.
 for(const [r,[i,j,sign]] of rows.entries()){
  const p=primes[r],tau=Array.from({length:h},(_,v)=>+(v===i))
  if(mod(tau[i]+(j<0?0:sign*tau[j]),p)!==1)throw Error('mass')
  if(j>=0&&mod(tau[i]+sign*tau[j],p)===0)throw Error('separation')
 }
 if(rows.length!==h*h)throw Error('prime count')
}
console.log('four CRT banks checked')
```

An open quantitative question is the smallest composite modulus forcing h signed classes, particularly if the shore itself must be bipartite. This construction uses h² prime factors and an odd anchor; the original upper bound is one class per active prime.
