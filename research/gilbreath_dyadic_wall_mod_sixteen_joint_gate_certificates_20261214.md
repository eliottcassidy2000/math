# The next signed wall bit has a genuine two-gate interaction

Extend the [named-interval mod-eight ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/6abb44df749710283d1c7f0c08ecfd59bd219a16/cards/marked-ray-escape/gilbreath-dyadic-row-selection-for-signed-mass.md) using the [ordered chain coefficients](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md). At modulus sixteen a gate can affect the named source contribution without affecting it when toggled *alone*, even after retaining every single-gate contribution at this precision.

Fix the frozen backward wall cone at distance N. Write the even signed source as e_i=2 a_i, masking a_i to zero outside the chosen interval or source set. Apply the flat comparison gauge by w_i=(−1)^(N−i)a_i. A gate g=(a,j) has a mark m_g in {0,1} for deviation from the flat reference. For a row of several named sources, use a separate vector w in each component but keep the same named gate when it appears more than once. The signed transported answer modulo 16 is exactly
```
2 Σ_i binom(N,i) w_i  − 4 Σ_g L_g m_g + 8 Σ_{g<h} Q_gh m_g m_h   (mod 16),
L_(a,j)=binom(a,j) Σ_i binom(N−a,i−j) w_i               (mod 4),
Q_((a,j),(b,k))=binom(a,j) binom(b−a,k−j) Σ_i binom(N−b,i−k) w_i (mod 2)
                 when a<b, and 0 for two gates on the same layer.
```
Invalid binomials are zero. This is the path expansion: each marked comparison contributes 1−2m_g along any path through it, and three marks carry factor (−2)^3 times the even source, hence disappear. The coefficient for a pair is the product of its prefix, bridge, and sourced suffix, so actual marked pairs and not two independent interval residues enter. At dyadic distance the individual first-order support reduces to the familiar Lucas cubes. The quadratic term uses an additional Lucas bridge.

## The smallest marked example used here: a joint surprise at distance seven

Take N=7 and w supported at source i=3 with w_3=1. Let g=(3,0) and h=(6,3), both in layers of the minimal dyadic Boolean bank, and fix every other sign to its flat value. Then
```
L_g = binom(3,0) binom(4,3) = 4 = 0 mod 4,
L_h = binom(6,3) binom(1,0) = 20 = 0 mod 4,
Q_gh = binom(3,0) binom(3,3) binom(1,0) = 1 mod 2.
```
So the four frozen choices (0,0),(1,0),(0,1),(1,1) give **6,6,6,14 modulo 16**. They are identical modulo 8. Reading just tested one-gate effects on the flat chart misses this entire joint bit. The example is a physical paired-comparison toggle in a frozen cone, not a claim that those sources or sign settings come from an actual prime row.

## Actual consecutive-prime witnesses, without ties

Two **whole** depth-three cones already show the joint gap. Their consecutive prime lists are
```
5717, 5737, 5741, 5743, 5749
7741, 7753, 7757, 7759, 7789
```
and their half-gap rows are (10,2,1,3) and (6,2,1,15). Their whole prime labels agree mod 8; their complete half-gap residues mod 4 agree. With the **entire** full-gap row as source, the signed flat term is 8 mod 16 in both. In backward order (a,j), the signs at every gate with L_g≠0 mod 4 agree (masked record x10x10, where x means individually invisible and 1 is a negative comparison). Still the actual full-gap apices are 12 and 20, hence 12 and 4 mod 16. Every comparison is strict. Individual linear gate reads, even all of them together with the flat term, do not determine the next bit on actual prime cones.

There is also a tie-free distance-seven **named single-source** example with prime lists
```
941023,941027,941041,941093,941099,941117,941119,941123,941131
6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739
```
The prime labels agree mod 8. Their exact marked half-gap at index 3 is 3 in both. All eleven individually visible signs for that source agree, but its two integer transport coefficients are 3 and −1. The marked contributions from the full source 6 are 18 and −6, hence 2 and 10 mod 16. In particular this is a counterexample even with an identical fully signed source, not merely a source residue. Both pairs are interior cones, not the red wall starting at prime 2.

Finite replay (using trial division in every named interval and exact integer propagation):
```js
const fixtures=[
 [[5717,5737,5741,5743,5749],[7741,7753,7757,7759,7789],null,[12,4]],
 [[941023,941027,941041,941093,941099,941117,941119,941123,941131],
  [6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739],3,[2,10]]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function bin(n,k){if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
function read(p,mark){
 const check=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))check.push(n);
 if(check.join()!=p.join())throw Error("prime packet");
 const g=p.slice(1).map((x,i)=>(x-p[i])/2),N=g.length-1,signs=[];
 let y=g.slice();for(let t=0;t<N;t++){const z=y.slice(1).map((x,i)=>x-y[i]);
 if(z.includes(0))throw Error("tie");signs.push(z.map(Math.sign));y=z.map(Math.abs);}
 const f=g.map((z,i)=>mark===null||i===mark?z:0),w=f.map((z,i)=>(N-i)%2?-z:z);
 let flat=0,mask="",c=[1];for(let i=0;i<=N;i++)flat+=2*bin(N,i)*w[i];
 for(let a=0;a<N;a++){
   const n=Array(a+2).fill(0);
   for(let j=0;j<=a;j++){
    let L=0;for(let i=j;i<=N;i++)L+=bin(N-a,i-j)*w[i];
    const sign=signs[N-1-a][j];mask+=((L*bin(a,j))&3)?+(sign<0):"x";
    n[j]-=c[j]*sign;n[j+1]+=c[j]*sign;
   }c=n;
 }
 return [flat&15,mask,2*f.reduce((t,z,i)=>t+z*c[i],0)&15,g];
}
for(const [p,q,mark,want] of fixtures){
 if(p.some((v,i)=>(v-q[i])%8))throw Error("labels");
 const a=read(p,mark),b=read(q,mark);
 if(a[0]!==b[0]||a[1]!==b[1]||[a[2],b[2]].join()!=want.join()||
   (mark!==null&&a[3][mark]!==b[3][mark]))throw Error("ledger");
}
```

## Exact sign certificates for this precision

Subtract the known flat answer and divide by 4; the correction is now a vector-valued quadratic polynomial over Z/4, with each quadratic coefficient equal to twice its Q vector. Draw an undirected interaction edge for each nonzero Q vector. Once a set R of physical comparison signs has been read, the unread signs need no further queries **iff both** hold:
1. R covers the interaction graph (no edge has both ends unread).
2. For every unread g, the remaining linear vector −L_g + 2 Σ_{h∈R} Q_gh m_h is zero modulo 4.

Necessity follows by the two-bit mixed difference of the restricted polynomial (an unread edge cannot be present in a constant function), and then by the single-variable difference. Sufficiency follows from substitution. If the board is promised all flat on the signs read, the smallest certificate consists of all nonzero-linear vertices plus a minimum vertex cover of the quadratic graph induced on the other gates. A fixed nonadaptive family for *all* frozen boards must read every gate with a nonzero linear vector or incident quadratic edge, because for each such gate some setting of the others makes it matter. On two selected layers the cover part is bipartite. The criterion is a decision certificate in the independent frozen-sign model, not a lower bound for a probe using an external proof of actual prime-sign dependencies. In particular the two gates of the distance-seven example cannot be dismissed after two separate finite differences at the same flat reference.

Three archive routes: [finite-place genus tests](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/jc2-degree18-bc-algebraic-finite-place-genus-floor-opus-20260725.md) for distinguishing a genuine joint local obstruction from a vanishing one-place projection; [doubling as pairing](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/doubled-primes-doubling-is-pairing-s546.md) for following the factor of two to the precision where the pair becomes visible; and [the neighbor tournament lift](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-neighbor-tournament-lift-s431.md) for separating individual vertex information from the graph of which pairs actually interact. This finite sign ledger keeps the common signed interval information for a nominated wall time; it does not bound integer cancellation or decide Gilbreath.
