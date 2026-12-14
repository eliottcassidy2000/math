# Exact spectral parity credits for the Fermat phase quotient

The mixed fixed-bank lower bound at 200 wrong replies rises from 763 to **764**. At 10,000 wrong replies it rises from 39,173 to **39,176**; if extra slots are restricted to the large prime the latter bound is **39,181**. At 500 and 1,000 errors the large-prime-only bounds improve to **1,937** and **3,887**. The strongest earlier mixed bounds at 500 and 1,000 are unchanged by these certificates. The required retained slots and the target quotient remain the same.

**Graph calculation.** Put the nonnegative integer pair weights into a symmetric adjacency matrix A on the 64 named phase witnesses, with a zero diagonal. Let W be the weight sum over unordered edges. Write the parity of each completed reply word as a sign x_i. The total weight of pairs that owe the extra even-distance separation is exactly
```
(W/2) + (xᵀ A x)/4.
```
If A+hI is positive definite, then this is at least W/2−16h because xᵀx=64. This is the adjacency form of the usual spectral cut estimate; the new input here is an exact finite positivity certificate for the physical witness graph. No parity assignment or numerical eigenvalue approximation is assumed. The method improves the separate cheapest-896-weights surcharge in the [lag-weight parity addendum](https://github.com/eliottcassidy2000/math/blob/801670cf8ecdd8f37d6fe5204b6711540b97ea24/research/fermat_phase_weighted_physical_gap_cut_lower_bounds_20261214.md).

| Weight vector | W | positive diagonal shift h | rigorous parity credit |
|---|---:|---:|---:|
| Residue-sensitive U | 180160 | 512 | 81888 |
| Residue-sensitive V | 180160 | 501 | 82064 |
| Lag-only A | 120000 | 305 | 55120 |
| Lag-only C | 179936 | 506 | 81872 |

Use the exact distinct-slot ledger from the [residue-sensitive certificate](https://github.com/eliottcassidy2000/math/blob/f4a8788052522b4e03d09f87d46d71525bd72330/research/fermat_phase_residue_sensitive_weighted_parity_bounds.md). For each tested count m, reject it if its maximum paid weight including retained slots is below `W(2s+1)+credit`. The lag-only C vector illustrates why the strongest weighted parity proof need not also have the finest split into lag-residue edge classes.

**Exact replay.** Copy the model and `ledger` from the [residue-sensitive proof](https://github.com/eliottcassidy2000/math/blob/f4a8788052522b4e03d09f87d46d71525bd72330/research/fermat_phase_residue_sensitive_weighted_parity_bounds.md) through the end of `ledger`, without its final calls; then append this code. Fraction-free symmetric elimination computes the leading principal determinants of A+hI in order. Every pivot must be positive, which is exactly Sylvester's criterion; the divisions are checked to be exact.
```js
function credit(w,h) {
 const N=Array.from({length:64},(_,i)=>Array.from({length:64},(_,j)=>i===j?BigInt(h):0n));
 for(let k=0;k<G.length;k++)for(const [i,j] of G[k][3])
   N[Math.min(i,j)][Math.max(i,j)]=BigInt(w[k]);
 let last=1n;
 for(let r=0;r<64;r++){
   const d=N[r][r]; if(d<=0n)throw Error("nonpositive determinant");
   for(let i=r+1;i<64;i++)for(let j=i;j<64;j++){
     const a=d*N[i][j]-N[r][i]*N[r][j];
     if(a%last)throw Error("nonexact division");
     N[i][j]=a/last;
   }
   last=d;
 }
 return w.reduce((z,x,i)=>z+x*G[i][2],0)/2-16*h;
}
const U=[79,92,93,90,96,90,82,91,89,80,100,88,98,113,89,90,78,82,103,92,99,89,84,85,83,81,103,104,102,96,76,76,94,96,100,89,92,87,113,108,105,112,99,102,95,102,106,108,109,109,90,112,99,111,97,104,103,96,96,107,91,106,82,84,81,83,126,107,96,104,93,100,98,94,83,86,82,78,87,87,71,71,103,94,94,91,92,97,95,89,105,109,107,117,89,90,87,87,89,83,98,81,102,92,89,103,88,86,86,63,86,86,103,107,92,87,86,86,96,102,102,94],V=[82,96,97,90,110,90,80,86,85,84,92,102,93,99,94,93,80,80,100,101,99,102,87,90,89,88,106,109,110,90,76,73,101,99,95,88,88,90,110,105,105,110,92,100,92,91,99,101,109,109,99,107,108,104,97,97,99,97,89,109,90,105,85,84,86,88,125,101,99,103,94,103,105,94,84,88,85,81,92,91,80,80,97,89,95,89,89,92,94,92,101,103,99,101,96,94,95,93,81,81,94,83,94,90,88,93,81,89,85,65,92,89,101,101,87,84,95,85,96,100,102,96];
const LA=[43,67,59,51,74,58,64,58,44,60,60,72,67,71,60,81,66,45,75,70,58,48,62,62,73,59,61,73,61,57,63,67];
const LC=[82,92,96,85,92,86,103,88,103,89,87,108,97,103,104,95,102,87,114,97,80,87,93,88,100,97,81,93,81,101,85,94];
const A0=G.map(([g])=>LA[g-1]),C0=G.map(([g])=>LC[g-1]);
for(const [w,h,s,m,mixed] of [[A0,305,200,763,true],[U,512,500,1936,false],[V,501,1000,3886,false],[C0,506,10000,39175,true],[C0,506,10000,39180,false]]){
 const c=credit(w,h), z=ledger(w,s,mixed,m);
 if(z.deficit+c<=0)throw Error([s,m,c,z]);
}
```

In the [signed tournament flip tally](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) the named incidence presentation keeps a symmetric matrix available; likewise here the symmetric named phase graph makes the quadratic form exact. The [Petersen probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) is another case where a concrete parity certificate carries more information than just counting unnamed outcomes. An [archived runner pair-sum search](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) similarly replaces a numerical approximation by a verifiable exact certificate at the point where a near-threshold conclusion depends on it. These are methodological connections, not a result on the lonely runner conjecture.
