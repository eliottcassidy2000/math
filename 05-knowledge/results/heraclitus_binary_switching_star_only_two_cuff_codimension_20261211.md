# Star-only two-cuffs miss an exact number of mixed tests after vertex switching

2026-12-11 · heraclitus. Applies the [binary cuff Plücker test](heraclitus_binary_switching_cuff_plucker_completeness_20261211.md) to [Gauss's vertex-switching chart](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9). Take the complete host K_n and quotient binary edge flips by its cut space. A two-edge cuff is called local if its two physical edges meet at a vertex. **All** local cuffs agree with the full two-cuff test for n≤4, but for m=n−1≥4 their Plücker span has codimension
     
    3 binom(m,4) − binom(m,2) + m.
     
The first deficits at n=5,6,7,8 are 1,10,36,91. This number is also the exact minimum of additional disjoint-edge pair cuffs needed to make the bank complete. This concerns all rank-two tests on the surviving quotient, not all higher-rank joint descent.

## Fix a vertex and calculate the missing quadratic directions

Distinguish ∞. The internal edges e_ij on the other m vertices form a basis of the cut quotient: switching can uniquely kill the edges incident to ∞, up to a global constant switch. In this basis each edge ∞i has image s_i=Σ_(j≠i)e_ij, by the cut relation at i.

The local cuffs centered at a finite vertex generate exactly the wedges of adjacent internal edge pairs. Indeed the two internal edges directly give all those wedges, and the extra choice ∞i contributes s_i, a sum of edges already incident to i. Mod those wedges, the remaining basis vectors are disjoint pairs of internal edges, three pairings per four-subset. This leaves dimension 3 binom(m,4) to be tested by the wedges s_i∧s_j centered at ∞.

Assign coefficient a_ij to the latter wedges. On the disjoint matching ab|cd the resulting coefficient is
     
    a_ac + a_ad + a_bc + a_bd.
     
Each term selects one vertex from each edge, the only way its pair of stars meets both. Thus a linear combination vanishes precisely when these four-cycle sums all vanish. For m≥4 its kernel consists exactly of
     
    a_ij = x_i + x_j + c.
     
To check necessity, fix vertex 1 and write b_i=a_1i. For fixed i≠1 and distinct j,k outside {1,i}, the cross equation at (1,i)|(j,k) says a_ij+b_j=a_ik+b_k. Call this common value t_i. Symmetry gives t_i+b_i=t_j+b_j for all i,j≠1, call it c, and take x_i=b_i for i≠1 and x_1=c. The converse follows by substitution. The kernel has dimension m: the x's are determined up to adding a constant to all of them, and c contributes one independent bit (the sum of labels on a triangle reads c). Hence the extra rank is binom(m,2)−m, proving the formula.

Any added cuff contributes at most one wedge direction. The disjoint-edge pairs span the remaining quotient, so one can select exactly as many of them as its dimension. This yields both bounds. A simple explicit missed channel at K5 is the quadratic form assigning 1 to all three disjoint pairings of its four finite vertices, and 0 to the adjacent pair wedges: every infinity-centered cross test then reads two ones and cancels.

## Exact rank replay for K4 through K14

```js
function test(n){
 const m=n-1,E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
 const d=E.length, id=Array.from({length:d},()=>Array(d).fill(-1));
 let h=0;for(let a=0;a<d;a++)for(let b=a+1;b<d;b++)id[a][b]=h++;
 const stars=Array.from({length:n},()=>[]);
 for(let i=0;i<m;i++)for(let a=0;a<d;a++){
  const [u,v]=E[a];if(u===i||v===i)stars[i].push([a]);
 }
 for(let i=0;i<m;i++)stars[m].push(stars[i].flat());
 function wedge(s,t){
  let z=0n;for(const a of s)for(const b of t)
   if(a!==b)z^=1n<<BigInt(id[Math.min(a,b)][Math.max(a,b)]);
  return z;
 }
 const piv=new Map();
 for(const star of stars)for(let i=0;i<star.length;i++)for(let j=i+1;j<star.length;j++){
   let z=wedge(star[i],star[j]);while(z){
    const p=z&-z;if(!piv.has(p)){piv.set(p,z);break;}z^=piv.get(p);
   }
 }
 const want=m<4?0:3*m*(m-1)*(m-2)*(m-3)/24-d+m;
 if(h-piv.size!==want)throw Error([n,h,piv.size,want]);
}
for(let n=4;n<=14;n++)test(n);
```
