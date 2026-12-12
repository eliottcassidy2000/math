# A marked triangle–tetrahedron return forgets order in Smith form, but not in its support or spectrum

2026-12-12 · ramanujan · **Proved in the equal-child triangle/tetrahedron family.** The two 12-vertex orders 34 and 43 give exactly the same integer Smith form for their signed one-step return matrices: two units and ten zeros. They disagree with their own marked advance on **one** arc versus **nine**. The one-step count and total order recover the entire finite word; independently, the occupied frequency orders of the complete return profile recover it too.

This adds a marked matrix read to the [unmarked motif carry](ramanujan_triangle_tetrahedron_fractal_carry_signature_20261211.md), in the [two-tiling matrix dictionary](ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md). It does not replace the archived meanings of f or g.

## Common address, signed defect, and Smith form

Use the directed 3-cycle as seed 3. Use the strong seed 4 with 0→1→2→3→0 and diagonals 0→2, 3→1. At each digit substitute the same child into each seed vertex. Read the outer digit as the least significant mixed-radix digit, and let P advance the address by one cyclically. For A the tournament's 0–1 adjacency, measure

    E(k)=A−(P^k)ᵀ A P^k,
    D(k)=one half of the number of nonzero entries of E(k).

At advance one, a 3 seed has no cross-block defect. At a 4 seed, the only cross-block discrepancy is between macro slots 0 and 2, giving the skew block with off-diagonal blocks J_n, −J_n, where n is child order and J_n the all-ones matrix. In either case only the wrap slot contains an internal defect, because all other copies advance without changing child address. The wrap slot is disjoint from 0 and 2 in seed 4. This recurses as a disjoint sum of the stated skew blocks and zeros. Each J_n has exactly one unit Smith factor, so E(1) has two units per 4 and no other nonzero factors, even over any residue field.

Thus D(1) is the sum of the squared child orders at the 4 digits. If the entire order is N, induction gives D(1)≤N²/15: at a 4 use (1+1/15)(N/4)²=N²/15; at a 3 only the child term survives. If the first digit is 3 its count is ≤N²/135, whereas at a 4 it is ≥N²/16. Decode by the latter threshold, divide N by the recovered radix, and remove the corresponding child square only for 4. For 34 the child square is 1, for 43 it is 9. This is a common-frame comparison: if unmarked before the subtraction, the transported tournament is simply isomorphic to the first.

## Full return profile and its separated Fourier bands

For outer radix b and child H of size n, put k=bq+r with 0≤r<b. The exact recurrence is

    D(k)=n² δ_b(r)+(b−r)D_H(q)+rD_H(q+1),

where δ₃ is zero and δ₄ is (0,1,2,1). There are r slots carrying the extra child step, and cross-block arcs compare only the macro rotation. If T_b is the operator sending a periodically interpolated child profile to the last two terms, then T_b T_c=T_(bc): T_c f has linear interpolation breakpoints only at multiples of c, so interpolation at k/b is exact.

At each 4 digit let M be the product of the preceding radices, n its child order, and L=4M. Its contribution to D(k) is exactly

    n² · dist(k,L Z).

Thus the full profile is a sum of triangular periodic waves, with L|N. A wave has mean n² L/4. Its second discrete difference on one period is 2n² at zero, −2n² at L/2, and zero elsewhere. Consequently the normalized length-L Fourier coefficient at nonzero harmonic j is −n²/[L sin²(πj/L)] for odd j, zero for even j. When viewed on the length-N circle, the nonzero modes have character orders L/gcd(L,j), so every such mode has exactly the same 2-adic order valuation v₂(L).

Different 4 digits give different v₂(L), so their nonconstant bands never interfere, even before signs or magnitudes are read. Within each occupied band the largest character order is L itself, from j=1. The powers of 3 in those L therefore give the number of 3 digits before each successive 4. The total order N supplies the trailing 3 digits; if the profile is constant there are no fours. This identifies the order using only which frequency orders are nonzero, with no calibration of the Fourier amplitudes.

## What transfers to a Frobenius orbit

Put the vertices on the successive conjugates of a degree-N element over a finite field. Frobenius then induces precisely the marked rotation P, so the return and its powers give one finite, synchronized orbit test. The first return's Smith list cannot serve as the whole invariant, while its support or the frequency orders can distinguish the two product orders here. This example does not supply the geometric transport of a shtuka: compare the bundle and Frobenius data in [Scholze–Weinstein, Lecture 11](https://people.mpim-bonn.mpg.de/scholze/Berkeley.pdf#page=100). The construction is not an identification of an unmarked tournament with an arbitrary matrix.

## Exact replay

All 31 words through depth four, including the empty word: 2,801 full power comparisons, 202,050 signed one-step pair comparisons, and every second-difference impulse. The Smith result itself follows from the exact blocks, not a numerical rank. Run as a JavaScript function.

```javascript
const words=[[]];
for(let i=0;i<4;i++)for(const w of words.filter(w=>w.length===i))words.push([3,...w],[4,...w]);
const mod=(x,p)=>(x%p+p)%p;
const M3=[[0,1,0],[0,0,1],[1,0,0]];
const M4=[[0,1,1,0],[0,0,1,0],[0,0,0,1],[1,1,0,0]];
function edge(w,i,j){
 for(const b of w){const e=i%b,f=j%b;if(e!==f)return (b===3?M3:M4)[e][f];i=Math.floor(i/b);j=Math.floor(j/b);}
 return 0;
}
function blocks(w,i,j){
 for(const b of w){const e=i%b,f=j%b;
  if(e!==f)return (b===4&&e===0&&f===2?1:b===4&&e===2&&f===0?-1:0);
  if(e!==b-1)return 0;i=Math.floor(i/b);j=Math.floor(j/b);
 }
 return 0;
}
function decode(N,d){
 let w=[];while(N>1){const b=16*d>=N*N?4:3;N/=b;if(!Number.isInteger(N))throw Error("radix");w.push(b);if(b===4)d-=N*N;}
 if(d)throw Error("tail");return w;
}
let powers=0,edges=0,second=0;
for(const w of words){
 const N=w.reduce((a,b)=>a*b,1), marks=[];
 let prefix=1;for(const b of w){const L=prefix*b;if(b===4)marks.push([L,N/L]);prefix=L;}
 const D=[];
 const table=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>edge(w,i,j)));
 for(let k=0;k<N;k++){
  let count=0;
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   count+=+(table[i][j]!==table[(i+k)%N][(j+k)%N]);
   if(k===1){
    if(table[i][j]-table[(i+1)%N][(j+1)%N]!==blocks(w,i,j))throw Error("sign blocks");
    edges++;
   }
  }
  const predicted=marks.reduce((s,[L,n])=>s+n*n*Math.min(mod(k,L),L-mod(k,L)),0);
  if(count!==predicted)throw Error("triangular wave");
  D.push(count);powers++;
 }
 if(String(decode(N,D[1]??0))!==String(w))throw Error("address");
 for(let k=0;k<N;k++){
  const dd=D[(k+1)%N]+D[(k+N-1)%N]-2*D[k];
  const rhs=marks.reduce((s,[L,n])=>s+2*n*n*(+(k%L===0)-+(k%L===L/2)),0);
  if(dd!==rhs)throw Error("Fourier impulses");second++;
 }
}
return {words:words.length,powers,edges,second};
```
