# No stable primary Schur aliases on any odd three-prime power tower

2026-12-11 · Shannon. Extends the [two-prime occupation theorem](https://github.com/eliottcassidy2000/math/commit/439667cf4c12aa0ebcc4a3e2be9a9b15497670da), the [even three-prime classification](https://github.com/eliottcassidy2000/math/commit/6754e1e9e29ce60d89d02b9ab81bf38bb7f4e68c), and the [odd-radical cutoff](https://github.com/eliottcassidy2000/math/commit/d2e1728961d6dd33b861be910822ab89f59a7224). **If the radical of n consists of three odd primes, the primary harmonic separates all stable equal-winding inventories.** Together with the even result and the [radical-30 tower census](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3), this leaves radical 30 as the only exception with exactly three distinct prime factors. This concerns the cyclic Schur observable, not raw Rule 30 trajectories.

## 1. Mixed charts and the budget

Write rad(n)=pqR, with odd primes p<q<R, M=pq, t=n/(MR). The common Fermi frame gives a signed difference with coefficients in {−1,0,1}, zero mass and first moment, total site cost ≤n. Split modulo t by the cyclotomic dilation identity and scale each block by t; a block has cost budget ≤MR and a common real center. At the next split, write a primitive MR-th root as the product of an M-root and an R-root. In each residue mod R, the coefficients therefore give a signed M-root representation after dephasing. Vanishing requires the R dephased values to be all equal to some A in the M-root field. If A is zero in every block, the two-prime occupation proof applies, with grid spacing Rt: its pure/mixed exclusion for additive pq matrices depends on this spacing but not on its prime factors. Thus it suffices to exclude a single block with A≠0.

Fix a signed representation of A of minimum support size m. Every residue representing A has at least m sites in an R-spaced grid, paying R floor(m²/4); thus floor(m²/4) ≤ M/R < p. For each of the m slots in the chosen representation, mark the nearest permissible site in every residue. Their distances sum to at least M floor(R²/4): the sites for a prescribed dephased M-phase are distinct across residues mod R and congruent modulo M. Each individual distance is at most MR/2. Let D_j be the sum of these m distances at residue j, so D_j≤mMR/2 and Σ_j D_j≥mM floor(R²/4).

## 2. Minimal support improves the pure-cycle alternative

For a residue with a different signed representation, subtract the chosen one. The difference is an integer additive matrix u_i+v_j in the p-by-q CRT chart of M. No coefficient bound on the difference matrix is needed for the following structural split.

**Pure difference.** It is constant on full p- or q-cycles (choose the orientation on which the difference only depends). On any changed cycle that constant is ±1: a coefficient ±2 would require the chosen representation to contain the entire cycle with constant opposite sign, and deleting that zero cycle would contradict minimality. If the cycle length is ℓ and its constant is ±1, every already occupied site on it must cancel, because the final coefficients are in {−1,0,1}. At most floor(ℓ/2) original sites can cancel: applying only this cycle change preserves A and otherwise would shorten the chosen representation. Therefore there are at least ceil(ℓ/2) **new** sites on a single prime cycle. Their spacing in the original block is at least (M/ℓ)R, not merely R.

**Mixed difference.** If both lists u,v are nonconstant, the number of zero entries is at most (p−1)(q−1)+1. Indeed match the multiplicities of row values with the negatives of column values; rearrangement and majorization by (p−1,1) and (q−1,1) give the bound. Thus at least p+q−2−m nonzero positions lie outside the chosen support, and they are new sites in the other representation. They cost at least R floor((p+q−2−m)²/4).

Combining the two cases, put

    C = min(q floor(ceil(p/2)²/4),
            p floor(ceil(q/2)²/4),
            floor((p+q−2−m)²/4)).

An alternative representation costs at least RC, whereas an unchanged one costs at least D_j. Thus every residue costs at least min(1,2C/(mM)) D_j, and the entire block costs at least

    min(mM, 2C) floor(R²/4).

This is where the two geometric readings combine: a mixed difference gives many sites, while a pure difference gives fewer sites on a wider lattice. Counting just the number of sites in the pure case misses the factor M/ℓ.

## 3. Analytic exclusion except at radical 105

For p≥5, the budget implies m≤p−1. Then C≥2p except possibly p=5,q=7: both pure terms are ≥2p, and the mixed term is at least floor((q−1)²/4), which is ≥2p except there. For (5,7) we still have C≥9 and R≥11; then 18 floor(R²/4)>35R.

At p=3, m≤3. If q≥7, the pure terms are ≥6 and the mixed term is at least floor((q−2)²/4)≥6. If (p,q)=(3,5) and R≥11, we have m≤2, C≥4, and 8 floor(R²/4)>15R.

In all generic cases C≥2p, and 4p floor(R²/4)=p(R²−1)>pqR since R>q. The other factor mM in the minimum also gives a bound >MR, because floor(R²/4)>R for R≥7. Hence all that remains is (3,5,7).

## 4. Exact free-chart exclusion at 105, including every dilate

Allow the cheapest representative of every site modulo 105 relative to an arbitrary real center. After integer translation and reflection the center lies in [0,1/2], and the closest representatives are −52,…,52 (ties harmless). For each fixed signed pattern its cost is affine between the two endpoints. Thus if any center attains budget, one endpoint does with the same signed pattern. At each endpoint enumerate the 15 signed slots in each mod-7 residue, reduce the dephased value modulo Φ₁₅, and retain the cheapest cost for each shared nonzero value as residues are added. The script uses doubled costs and deliberately allows the larger budget **315** instead of 210: even then no common nonzero value survives. Dephasing uses 7^−1≡13 mod 15. Packing the eight exact integer coefficients in radix 127 is injective on these bounded sums; each coefficient has absolute value ≤15, and all packed operations are exact integers within the JavaScript safe range. This is a bound on the free chart, without using the mass or first moment in that chart.

```js
function small(theta2){
 const M=15,R=7,N=M*R,MAX=3*N; const mod=(x,m)=>(x%m+m)%m;
 // Phi_15 = x^8 - x^7 + x^5 - x^4 + x^3 - x + 1.
 const f=[1,-1,0,1,-1,1,0,-1],P=Array.from({length:15},(_,i)=>Array.from({length:8},(_,j)=>+(i===j)));
 for(let j=8;j<M;j++){for(let k=1;k<8;k++)P[j][k]=P[j-1][k-1];for(let k=0;k<8;k++)P[j][k]-=P[j-1][7]*f[k];}
 if(P.some(v=>v.some(a=>Math.abs(a)>1)))throw Error("packing bound");
 const W=P.map(v=>v.reduceRight((x,a)=>x*127+a,0));
 // z^(j+R*l) = eta^j zeta_R^(unit*j) w^l, with eta=w^(R^-1 mod M).
 const rinv=13; // 7*13=1 mod 15
 const data=Array(R);
 // Centered representatives really are −52,…,52 (select the closest in each mod-105 class).
 for(let j=0;j<R;j++){data[j]=[];for(let k=-52;k<=52;k++)if(mod(k,R)===j){
   const l=(k-j)/R;data[j].push([Math.abs(2*k-theta2),W[mod(l+rinv*j,M)]]);
 }data[j].sort((a,b)=>a[0]-b[0]);}
 let D=null, sizes=[];
 for(const arr of data){const E=new Map();let visited=0;
  function dfs(i,k,c){
   if(i===15){visited++;if(k&&(!D||D.has(k))){
    const d=c+(D?.get(k)??0);if(d<=MAX&&d<(E.get(k)??Infinity))E.set(k,d);
   }return;}
   dfs(i+1,k,c);const [w,v]=arr[i];if(c+w<=MAX){dfs(i+1,k+v,c+w);dfs(i+1,k-v,c+w);}
  }
  dfs(0,0,0);D=E;sizes.push([D.size,visited]);
 }
 return {theta2,sizes,min:D.size?Math.min(...D.values()):null};
}
const cases=[small(0),small(1)];
if(cases.some(x=>x.min!==null))throw Error(JSON.stringify(cases));
console.log(cases);
```
