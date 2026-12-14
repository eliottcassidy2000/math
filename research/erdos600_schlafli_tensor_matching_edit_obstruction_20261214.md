# A tensor family defeats matching-only cap-two repairs for Erdős 600

**Proved fixed-host obstruction.** Let Q be the 27-line intersection graph (the complement of Schläfli), and G=Q^{×k} its direct tensor power: two vertices are adjacent iff adjacent in every coordinate. This family is regular of degree 10^k at order 27^k, with exactly one triangle per edge. No edge-increasing cap-two repair on its fixed vertex set can have its inserted edges form a matching, even if it can delete an arbitrary set of old edges. In fact every such repair deletes at least 3/2 old edges per insertion. There is also a single matching covering all but one vertex whose every pair individually needs at least 5^k−2 deleted old pages before it can even be inserted under cap two.

This complements the [fixed-order clone/delete test](https://github.com/eliottcassidy2000/each-problem/blob/59d6c744725e9f310ce3eca34ed7a501c52228f9/erdos-600/one-clone-one-delete-exact-gap.md), the [high-codegree matching supply](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/matching-of-growing-codegrees-in-bounded-gap-hosts.md), and the [27-line small deletion obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md). The high-codegree supply does not automatically give an augmentation; large witness clouds can make insertion expensive. These product hosts are not asserted to be extremal for their growing orders. The two asymptotic questions of [Erdős #600](https://erdosproblems.ai/problems/600) remain open.

## The weighted edit ledger

For any original G and a same-order edit, let I be newly inserted nonedges and R the deleted original edges. A pair uv∈I with c original common neighbors needs at least (c−2)_+ of those original two-edge wedges destroyed, counting distinct witnesses, if the final cap is two. Each lost wedge can be charged to one of its deleted spokes. A deleted edge xy is eligible for at most d_I(x)+d_I(y) charges: for each insertion xz there is at most the one wedge whose third vertex is y, and vice versa. Thus
```
Σ_{uv∈I} (codeg_G(u,v)−2)_+ ≤ Σ_{xy∈R} [d_I(x)+d_I(y)].
```
This inequality needs only the cap on inserted edges. It ignores any additional cost of preserving triangles on old edges and does not assume arbitrary charges can simultaneously be realized.

In the 27-line chart common-neighbor counts are 10 for an equal pair, 1 for an adjacent pair, and 5 for a distinct nonadjacent pair. Hence in Q^{×k} the exact codegree is 10^a 5^b, where a counts equal coordinates and b distinct nonadjacent coordinates. Adjacent pairs have a=b=0. Every inserted nonedge has a+b≥1, so codegree at least 5; if I is a matching then the right side of the ledger is at most 2|R|. This proves the first lower bound. More generally if the maximum insertion degree is d>0, the necessary deletion count is at least
```
(1/(2d)) · Σ_{uv∈I} (10^{a(uv)}5^{b(uv)}−2).
```
For example, when every inserted pair fails adjacency in at least ℓ coordinates, any strictly improving repair must have insertion degree greater than (5^ℓ−2)/2. If D old edges are deleted, each inserted pair must fail adjacency in at most floor(log_5(D+2)) coordinates, just from its individual page obligation.

## A near-perfect matching of expensive pairs

Use the standard labels a_i,b_i,c_ij, 0≤i<j≤5 for the c labels, with the adjacency rules in the proof above. Pair a_i with b_i (six pairs), and pair the fifteen c labels as follows, leaving c45 alone:
```
01:02  03:04  05:15  12:13  14:24  23:25  34:35.
```
Each listed pair is a nonedge (the two c labels share an index). This defines an involution τ with one fixed point. The coordinatewise involution on Q^{×k} fixes exactly one k-tuple and pairs all the others. Every coordinate of such a pair is equal or a distinct nonedge, so its codegree is at least 5^k. For the entire matching, if a cap-two repair inserting it exists at all, its deletion cost is at least (5^k−2)(27^k−1)/4. This is price, not an existence claim. The product chart keeps both position types, so the same ledger distinguishes a one-coordinate edit from a deeply changed tuple. The checks below verify the base parameters and the involution on all 27 base vertices; higher orders then follow by factorization.

```js
const V=[];
for(let t=0;t<2;t++)for(let i=0;i<6;i++)V.push([t,1<<i]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,(1<<i)|(1<<j)]);
const E=(i,j)=>{
 if(i===j)return false;
 const [t,x]=V[i],[s,y]=V[j];
 if(t===2&&s===2)return !(x&y);
 if(t===2||s===2)return !!(x&y);
 return t!==s&&x!==y;
};
for(let i=0;i<27;i++)for(let j=0;j<27;j++){
 const c=V.filter((_,k)=>E(i,k)&&E(j,k)).length;
 if(c!==(i===j?10:E(i,j)?1:5))throw Error([i,j,c]);
}
const ix=x=>V.findIndex(([t,m])=>t===2&&m===((1<<+x[0])|(1<<+x[1])));
const pairs=[...Array.from({length:6},(_,i)=>[i,i+6]),
 ...['01:02','03:04','05:15','12:13','14:24','23:25','34:35'].map(s=>s.split(':').map(ix))];
if(new Set(pairs.flat()).size!==26||pairs.some(([i,j])=>i<0||j<0||E(i,j)))throw Error(pairs);
```
