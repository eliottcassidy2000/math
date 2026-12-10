# At least 160 replacements in the eight-symbol Moore-57 triple template

December 10, 2026. Extends the [reader spectral-repair argument](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md) and the [eight-cost contact bound](moore57_triple_template_150_replacements_20261210.md). The bound concerns the common marked-edge chart and does not settle Moore-57 existence. The two remaining size regimes separate: at most 55 touched branches require at least 165 replacements, while the full 56-touched rail requires at least 160.

## 1. Two independent triple words have joint support at least 44

Work with the 56 row vectors v_T=(1_T(i)−1_T(7))_(i=0,...,6). Their dot products read the triples on centered point coordinates. The maximum number of these rows of rank at most five over F_101 is 12. The following exact enumeration certifies this. A set with at least two rows contains two distinct independent rows; by permuting the eight points the first can be 012 and the second one of 345,034,013 according to the intersection size. These point permutations are invertible on the centered coordinate space over F_101. Extend those rows to a basis of dimension five using triple rows if necessary (all rows span dimension seven). Thus checking all three extra rows in the three charts suffices. Over Q, a set of rank at most five has rank at most five after reduction, so the finite-field bound suffices over R too.

~~~javascript
const p=101, a=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
  const t=[i,j,k];
  a.push([t.join(""),Array.from({length:7},(_,l)=>+t.includes(l)- +t.includes(7))]);
}
const mod=x=>(x%p+p)%p;
const inv=Array.from({length:p},(_,i)=>{
  for(let j=1;j<p;j++)if(i*j%p===1)return j;
  return 0;
});
function reduce(v,b){
  v=v.slice();
  for(const [u,j] of b){const c=v[j];if(c)for(let k=j;k<7;k++)v[k]=mod(v[k]-c*u[k]);}
  return v;
}
function add(v,b){
  const x=reduce(v,b),j=x.findIndex(y=>y!==0);
  if(j<0)return null;
  return [...b,[x.map(y=>mod(y*inv[mod(x[j])])),j]].sort((a,b)=>a[1]-b[1]);
}
for(const t of ["345","034","013"]){
  const b=add(a.find(x=>x[0]===t)[1],add(a[0][1],[]));let peak=0,n=0;
  for(let i=0;i<56;i++){
    const u=add(a[i][1],b);if(!u)continue;
    for(let j=i+1;j<56;j++){
      const v=add(a[j][1],u);if(!v)continue;
      for(let k=j+1;k<56;k++){
        const w=add(a[k][1],v);if(!w)continue;n++;
        peak=Math.max(peak,a.filter(x=>reduce(x[1],w).every(y=>y===0)).length);
      }
    }
  }
  console.log(t,n,peak);
}
~~~

The outputs are respectively (24034,12), (24228,12), (23776,12). Here the raw entries are −1,0,1, and reduction reads them modulo p; the modular normalization in add also covers the first insertion. Thus two independent codewords cannot be supported on as few as 32 slots.

## 2. The ten-touched rail requires 165 edits

The signed support charge gives M_i≥30 at ten touched branches and already gives R≥165 at every touched count from 11 through 55. Fix a source i at touched count ten, and suppose its total cost N is 31 or 32 (30 was excluded in the [previous note](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md)). Use its raw incident differences z_j=(B_ji−C_ji)x, with x generic in W_i. All the moved coordinates are nonzero. For every untouched branch k the sum of their transports lies in W_k, and if nonzero has support at least 30.

Choose the sign of x so that at most floor(N/2) raw coordinates are negative. A fixed positive coordinate needs a different negative mate for each outside row at which the sum is zero, by absence of squares. Thus there are at least 47−floor(N/2) nonzero rows. In a nonzero row at most 2(N−30) raw positions participate in collisions: the transported support has at least 30 distinct sites and a collision group of size q uses q−1 excess sites, with q≤2(q−1). On all collision-free positions the raw input functionals are proportional, since the sum as a linear map has rank exactly one by section 1. Any two such large sets of collision-free positions overlap.

For N=31, at least 32 rows are nonzero, and a fixed raw coordinate can collide in at most 30 rows. Hence every coordinate is collision-free somewhere, so all the N input functionals are proportional. This forces disjoint swaps along a common point difference, as in the previous note, contradicting odd N. For N=32 there are at least 31 nonzero rows. In the only potentially borderline case, precisely 16 coordinates of each sign and 16 cancelled rows, choose a positive coordinate from a table with a negative coordinate (any nonzero difference has sum zero). That negative coordinate in the same block can never be a mate. Hence in fact there are at least 32 nonzero rows, and any fixed raw coordinate has at most 30 possible mates because its own block moves at least two positions. Again all functionals are proportional.

Accordingly when N=32, normalize the raw values to ±1. Use d for the number of letters on each side of the signed point difference, and m for the largest table cost. At least 31+m/2 outside rows are nonzero, by the negative mate count relative to the largest table. In each, the transported raw sum has integral entries and support at least 30, so its squared norm is at least 30. As before this is a reading of BΠz, and ||Πz||²=dΣ r_j²/30. Hence
    31+m/2 ≤ 64 d Σ r_j²/900.
If d=3, m≤2 is impossible directly. If d=2, m≤6 is impossible by Σ r_j²≤32m. If m=8, the inequality forces Σ r_j²≥247, requiring exactly four costs eight (any other list of positive even costs ≤8 with sum 32 has Σ r_j²≤232). Then Πz is supported on only four branches. Writing y=Πz, B²+B=56I and the within-those-branches norm ≤3 give ||By||²≤59||y||². Replacing 64 by 59 excludes the four costs eight.

For d=1, m≤16 is impossible by Σ r_j²≤32m, and m=18,20,22 are impossible by Σ r_j²≤m²+(32−m)². Thus m≥24. All uncollided positions of the largest transported block agree with its full 30-slot point-pair word; at most two of its own positions can be involved in collisions, since each such position uses a separate excess site. The difference between the transported full word and the transported raw sum is a reader word and has support at most 30+32−2(m−2)<30. It vanishes. Fix a slot in a small receiving branch (there is one by minimum broken degree two). At each nonzero outside row it meets a missing slot from the largest full word, or must meet another small-block slot: off the missing slots the largest block and the full word already agree. Each such mate can occur only once by absence of squares. There are at most (30−m)+(32−m−1)≤13 candidate mates, fewer than 31+m/2. This excludes N=32, proving all ten incident costs are at least 33.

## 3. The 56-touched rail requires 160 edits

Use H=(C²+C−56I)|_reader from the previous note. It is nonzero, has zero diagonal blocks, and commutes with C. Put w_i=(M_i−8)_+, L=Σw_i, and h equal to the number of noncheap touched branches. Each H edge needs w_i+w_j≥14. For R≤159 the eight-cost contact ledger gives h≥17 and L≤(4/3)(2R−280−h)≤28.

If the reference branch is active in H, some M_i≥30, so one w_i≥22 and the other weights total at most six. Thus H is supported on a single star. Such a star must either be empty or have all 56 leaves, because any isolated H row combined with CH=HC excludes a degree-one H column. To rule out the full star, identify the seven-dimensional reader spaces using the orthogonal comparison blocks from the center to the leaves. In these coordinates all such C-blocks are identity. Commutation in the leaf×leaf blocks shows every center-to-leaf H block equals the same self-adjoint matrix X. Write J for the column of 56 identities and D for the leaf×leaf comparison. The identity defining H then gives DJ=J(X−I). On the isometrically normalized constant leaf subspace and the center, C therefore has blocks (0, sqrt(56)I; sqrt(56)I, X−I). The leaf diagonal of H is zero in this restriction, so X²−X=0. The invariant orthogonal complement has dimension 385 and its comparison has only eigenvalues 7 and −8. As the whole comparison has trace zero, the trace on the complement is 7−rank X, between zero and seven. But the trace of those two eigenvalues in dimension 385 is 7·385 modulo 15, namely ten. Contradiction.

If the reference is isolated, every active H vertex has at least two H neighbors. Let b be the second-largest active weight. If b≤13, every active weight outside the largest two is at least 14−b. Writing their number as k gives L≥2b+k(14−b); since L≤28, k≤2. If b≥14, L≤28 forces exactly two weights 14 and all others zero. This would require R=159, h=17, and equality in the eight-cost contact ledger. Both cost-22 branches and every branch of cost at least eight must then use all their degree on cheap contacts, and cost seven is impossible because its contact charge has slack. The total excess above six is 60: after the two cost-22 branches spend 32, exactly fourteen cost-eight branches spend the remaining 28, leaving one cost-six branch. It cannot touch a cheap branch or a saturated high branch, and it has no other low branch available. This contradicts minimum broken degree two.

The remaining case has at most four active H branches T. Take a unit vector y in im H. Both y and Cy are supported on T and y lies in the reader, since C commutes with H there. Inside T the true adjacency B has block norm at most |T|−1. Outside T, By=(B−C)y. A mismatch row has difference of two triple evaluation functionals with squared norm at most 6/15=2/5 on the centered reader (use the reader Gram matrix 15I). Therefore the squared Frobenius norm of the outside mismatch map from the reader on T is at most (2/5)Σ_(i∈T)M_i, and
    ||By||² ≤ (|T|−1)² + (2/5)Σ_(i∈T)M_i ≤ 9 + (2/5)(32+28) = 33.
This contradicts ||By||²≥49 from the exact centered spectrum. Thus R≤159 is impossible.

## Concurrent synthesis: 162 across all support sizes

[Hadamard's four-branch reduction](moore57_spectral_repair_low_budget_k4_20261210.md) says that at 161 edits or fewer on the 56-touched rail, the defect H can only be supported on four branches, all six blocks nonzero. [Euler's trace argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796933965456129) excludes every nonzero H supported on at most eight branches, independent of the edge pattern. Indeed tr H=0 from its diagonal blocks. On its nonzero range, C acts within the support and has norm at most seven if the support has size at most eight. Thus each eigenvalue \(\lambda\) there contributes strictly negatively to \(\operatorname{tr}H\), since \(\lambda^2+\lambda-56=(\lambda-7)(\lambda+8)\le0\), with equality excluded on im H. This is impossible. The remaining rails need 165 by sections 1–2, so the combined all-support lower bound is **162**.
