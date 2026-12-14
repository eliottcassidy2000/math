# Opposite prime-ending corridors force odd cells in each dyadic phase

**Proved.** At any depth d=2^r−1 in the half-gap difference array, an actual corridor from a run of at least 2^r primes ending in 1 mod 4 to one of at least 2^r ending in 3 mod 4 (or vice versa) contains an **odd number of odd row cells in every column residue modulo 2^r**. Same-color endpoint runs instead give an even number in every phase. The conclusion measures columns, not the numerical residues of the primes themselves. Thus in the prime-3 array, for every residue class j mod 2^r, there are Ω(log X) odd cells in that class supported by primes ≤X, uniformly for 2^r−1≤c log log X, by the [disjoint opposite corridors](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) coming from [Maynard's localized congruent strings](https://arxiv.org/pdf/1405.2593#page=12), equation (6.26). For every **fixed** r, this also gives Ω(X^(5/12−ε)) in *each* phase, and an odd cell of every phase inside every sufficiently large [Y,Y+Y^(7/12+ε)]. Use the two constant blocks in [Fermat’s short-interval lemma](https://github.com/eliottcassidy2000/math/blob/f1f60dff172e5a732a5bc7b8686a7959fe6a235d/research/fermat_gilbreath_short_interval_odd_cells_and_filter_rank_20261214.md), then partition into disjoint numerical intervals at that scale. This power-law statement is not uniform for growing r. Neither count guarantees an odd reading in any specified prime-3 apex cone.

## Phase charge at a dyadic cut

Let b_i=(p_i−1)/2 mod 2, and let the forward binary difference be Δ. The absolute-difference array agrees with binary Δ modulo 2, so row d on the half-gaps is Δ^(d+1)b. For d=P−1, P a power of two, Frobenius gives (Δ^P b)_i=b_i+b_(i+P) over F₂. In a finite corridor for which the initial and final P bits are constant, each column phase is a chain with first and last bit equal to their respective plateau colors. The XOR of its edge differences is exactly the color contrast. Any valid output window stays within the corridor; extra constant extension contributes no odd cells. Absolute column phases can be tracked because shifting the corridor simply permutes the phase labels. Each phase therefore receives an odd cell within every opposite corridor, not just one in total. For the prime statement one can take the disjoint [T,3T] boxes for T=4^u, X^(1/2)≤T≤X/3, as in the cited application. Both color strings exist in each box uniformly up to a small multiple of log log X. The corridors are disjoint in global row addresses, so each phase gets Ω(log X) witnesses with no iid assumption.

The phase charge is exact, including the same-color case. Thus if a read of the entire corridor produces a spurious single odd-cell flip, it cannot still have the announced plateau contrast in every phase. The statement is directional and finite, not a density estimate.

## General depth: repeated residue strips

For general d, take P any dyadic power strictly greater than d. Reduce the finite corridor defect polynomial F modulo z^P−1 and call the degree-<P polynomial G. Its coefficients are the parities of defect counts in those phases. The [corridor multiplicity calculation](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) gives exact multiplicity d at z=1 for opposite anchor colors, and multiplicity at least d+1 for equal anchor colors. Reduction subtracts a multiple of (z+1)^P, so exact multiplicities below P are unchanged, and larger ones reduce to zero. This preserves the exact valuation label, not the positions or number of defects inside a phase.

In particular if d=P−Q+e for a dyadic divisor Q of P and 0≤e<Q, the phase vector is P/Q repetitions of a Q-bit strip with polynomial of exact multiplicity e for opposite colors. Indeed (1+z)^(P−Q)=1+z^Q+⋯+z^(P−Q). Dividing G by this factor leaves degree <Q, hence its copies do not overlap. If e=0 the strip has odd weight; at Q=1 it is the all-ones rule above. At an arbitrary d the defect count itself can be much higher than the number of odd phases; cells in the same phase may cancel in pairs. A single step attains the original Hamming-weight lower bound and also shows why a specific absolute phase need not charge at arbitrary depths.

This is the complementary projection to the [periodic prime-ending repair chart](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f): instead of choosing repairs by phase, it keeps the endpoint charge carried by actual parity defects.

## Exact replay

This checks 15330 finite corridors, both endpoint contrasts, phase multiplicity and repeated strips, using literal forward differences and division over F₂.

```js
let tests=0;
for(let d=0;d<=14;d++){
 const k=d+1,P=2**Math.ceil(Math.log2(k));
 for(let gap=0;gap<=8;gap++)for(let x=0;x<2**gap;x++)for(let end=0;end<2;end++){
   let a=Array(k).fill(0).concat(Array.from({length:gap},(_,i)=>(x>>i)&1),Array(k).fill(end));
   for(let j=0;j<k;j++)a=a.slice(1).map((v,i)=>v^a[i]);
   const b=Array(P).fill(0);a.forEach((v,i)=>b[i%P]^=v);
   let r=0,c=b.slice();
   while(c.length&&c.reduce((t,u)=>t^u,0)===0){
      for(let i=c.length-1;i>0;i--)c[i-1]^=c[i];
      c.shift();r++;
   }
   if(end ? c.length===0||r!==d : c.length&&r<=d)throw [d,gap,x,end,b,r];
   if(k===P&&b.some(v=>v!==end))throw b;
   for(let Q=1;Q<=P;Q*=2){
     const s=P-Q;
     if(d<s)continue;
     if(b.some((v,i)=>v!==b[i%Q]))throw [d,gap,x,end,Q,b];
   }
   tests++;
 }
}
console.log(tests);
```
