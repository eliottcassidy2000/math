# Frobenius trace is the multiplier in the Paley triangle amplifier

**PROVED for every prime p≡3 mod 4.** Mark a cyclic triangle in Paley(p), substitute B at its three vertices and A elsewhere, and compare two choices of the marking. Let A,B be equal-order, distinct tournaments with first directed induced-deck difference at d. Their first ordinary and strongly connected motif discrepancies are both **exactly 3d+1 if and only if the two marked elliptic curves have different Frobenius traces**. With equal traces the decks agree through 3d+1. In particular every cyclic triangle and its reflected marking work at p≡7 mod 8. This extends the [Paley(7) amplifier](fermat_paley7_twin_cycle_exact_motif_amplifier_20261211.md), not the higher-exponent eleven-slot marking construction.

## Four-slot context is a single elliptic statistic

Use x→a iff χ(a−x)=1. Fix the cyclic triple M={a,b,c}, let E_M be y²=(u−a)(u−b)(u−c), and write τ_M=p+1−#E_M(F_p). The cubic has three distinct roots. For x outside M the sign vector σ=(χ(a−x),χ(b−x),χ(c−x)) records how x attaches. Each singleton sign sums to zero over x outside M: over the full field its sum is zero, and at the two other marked sites the signs cancel because M cycles.

For any pair, the character product sums to −1 over the full field. To see this normalize the two roots to 0,1 and count v²=u(u−1); the change (2u−1−2v)(2u−1+2v)=1 gives p−1 points on that affine conic. Removing the third marked site subtracts precisely −1, since it sends to one member of the pair and receives from the other. Thus all three pair sign sums vanish off M. The triple product sum is τ_M by direct elliptic point counting and χ(−1)=−1. Fourier expansion of the three binary indicators now gives, for any pattern ε∈{−1,1}³,

    count(σ=ε) = [p−3 + ε₁ε₂ε₃ τ_M]/8.

So if n_k is the number of outside vertices sending to k of the marks,

    n_k = binom(3,k)[p−3+(−1)^(3−k) τ_M]/8.

Reflection x↦−x flips every sign and hence negates τ_M. Integrality forces τ_M≡p−3 (mod 8). Thus at p≡7 mod 8 the trace never vanishes, and the reflected pair always has distinct traces. At p=11 all marked traces are zero, as the normalized exact census below shows; p=19 already has traces 0,±8.

## The surviving term in the deck

Let L be the nonzero first homogeneous difference of the B and A decks, of degree d, and X the singleton. Use the graded substitution expansion from the Paley(7) proof: affine square multipliers and translations are transitive on vertices and arcs, so terms with fewer than three marked differences cancel. At degree 3d the marked motif is the same directed triangle. At 3d+1 terms with all unmarked slots empty still cancel, even if one marked difference uses degree d+1. Only one baseline singleton can contribute, with weight n=|A|.

By cyclic symmetry all attachment patterns with k sends into the marks produce the same aggregate for a fixed k. The k=3 or 0 term puts the singleton before or after the entire triangle. The k=1 or 2 term appends or prepends it to one of the marked children, as in the Paley(7) calculation. For marking difference Δτ=τ_M−τ_N, the nonstrong and strong parts of the first possible deck discrepancy are respectively

    n Δτ/8 · [X C(L,L,L)−C(L,L,L) X],
    3n Δτ/8 · C(LX−XL,L,L),

where juxtaposition is ordered join and C is cyclic triangle substitution. A global sign changes if the subtraction order changes. In either formula all coefficients are integers, since Δτ is a multiple of 8.

The strong vector on the second line cannot vanish when Δτ≠0. Ordered join is the free associative algebra on strong tournament types. A homogeneous element commuting with the singleton has only its singleton-power coefficient: choose a supported nonsingleton word with maximal leading singleton run to contradict commutation otherwise. The total coefficient of L is zero (the two children have equal order), so L is not a singleton power. Choose U with nonzero coefficient in LX−XL and F with nonzero coefficient in L. A cyclic join of U,F,F uniquely exposes its size d+1 block and its two d blocks as maximal proper modules; therefore its coefficient is the displayed nonzero scalar times [U](LX−XL)[F]L². If Δτ=0, both lines vanish and the lower terms were already zero. This proves the equivalence and the sharp first-order obstruction.

The outputs are ordinary A000568 nodes. Regularity gives the same score-multiset transfer as in the p=7 case. Reflection of the markings may make the outputs converses, e.g. when both children are self-converse, so this is not a converse-merged statement. No Hamiltonian or raw Rule 30 identity is implied. For equal-trace but inequivalent markings the next possible detector needs two external vertices; the one-vertex trace cannot settle it.

## Archive and replay

[The marked prime-field line in Paley(p³)](https://github.com/eliottcassidy2000/math/commit/edc15b45db67baac4e3c4208195a6af9becc4dd1) used an off-line vertex and an irreducible norm cubic. Here all three branch points are on the prime line and the trace is the first directed motif coefficient; the two constructions are distinct. Older [S68](../../00-navigation/S68.md) separates actual field actions from scalar invariants, a useful warning here: trace equality is a one-context obstruction, not a classification of marked triangle orbits. Reread the Paley adjacency setup in [Bonato–Gordinowicz–Prałat, p.2](https://math.ryerson.ca/~pralat/papers/2010_tournament.pdf#page=2) cited in the amplifier and their doubly regular comparison. The exact split-curve identity and its coefficient transfer above follow by the character and deck calculations, not an external existence bound.

Replay for normalized cyclic markings (0→1→λ→0), which cover all cyclic triples up to affine square maps and cyclic rotation. There are 609 markings and 84,803 field-point iterations across primes through 211.

~~~js
const isPrime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
let rows=0,phases=0;const small={};
for(let p=3;p<=211;p+=4)if(isPrime(p)){
 const ch=Array(p).fill(-1); ch[0]=0;
 for(let j=1;j<p;j++)ch[j*j%p]=1;
 const C=x=>ch[(x%p+p)%p];
 const spec=new Set();
 for(let l=2;l<p;l++)if(C(l)===-1&&C(l-1)===1){
  let t=0;const N=[0,0,0,0],P=[0,0,0,0];
  for(let x=0;x<p;x++){
   t-=C(x)*C(x-1)*C(x-l);
   for(const [M,V] of [[[0,1,l],N],[[0,p-1,p-l],P]]){
    if(!M.includes(x))V[M.filter(a=>C(a-x)===1).length]++;
   }
   phases++;
  }
  for(let k=0;k<=3;k++){
   const m=[1,3,3,1][k],s=k%2?1:-1;
   if(8*N[k]!==m*(p-3+s*t)||8*P[k]!==m*(p-3-s*t))throw Error([p,l,k]);
  }
  if(p%8===7 && !t)throw Error("mod 8");
  spec.add(t);rows++;
 }
 if(p<=23)small[p]=[...spec].sort((a,b)=>a-b);
}
console.log({rows,phases,small});
~~~
