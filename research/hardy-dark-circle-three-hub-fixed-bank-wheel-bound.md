# Three hubs cannot beat the wheel in a universal pair bank

For n≥6, a universal named-circle pair bank with at most three vertices of degree at least four has **at least 2n−2 edges**. The one- and two-hub case was already settled in the [nine-mark structural proof](https://github.com/eliottcassidy2000/math/blob/eaef267a6861fbf66cc2fe379c6f0bde935f2715/research/tournament-clock-nine-mark-unrestricted-fixed-bank-sixteen.md); the three-hub extension does not bound unrestricted banks with four or more hubs.

Use that proof's cubic-path reduction: a universal bank must be 3-connected, its edges between degree-three vertices each lie in exactly one triangle, and a nonwheel bank's cubic components are paths (singletons allowed). Each nonsingleton path has a common hub and two distinct endpoint hubs; a singleton meets three hubs. If there are c cubic vertices, s such path components and e hub-hub edges, the edge total is 2c+s+e. When there are exactly three hubs the only way below the wheel is s+e≤3.

- For s=1, either hub other than the common one has only one cubic neighbor and at most two hub neighbors, so cannot be a hub.
- For s=2, there is a hub common to no nonsingleton path; it sees at most two cubic neighbors and at most one hub edge because e≤1. It cannot be a hub.
- Therefore s=3 and e=0. Every hub receives one baseline neighbor from each component. To reach degree four, each must be the common hub on a path of at least two vertices. Hence the three components have three different common hubs, with no length restriction beyond two.

Now put two hubs in row zero and the third in row one. Each cubic path goes **entirely in the row of its common hub**. Columns are the components of the crossing-edge graph. The isolated-row hub touches exactly two crossing endpoints, one from each opposite-row path, giving row counts (2,1) in its column. The two other crossing edges connect the two outer hubs to the distinct endpoints of the isolated-row path, separately. Other vertices may be singleton columns. Every cell has at most two labels and both partitions vary, so the [rook-grid obstruction](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md) rules out the entire three-hub family below the wheel. The nine-vertex template is just its smallest member.

## A reusable single-hub cut filter

For more hubs, put a chosen hub H alone in row one among the hubs, and every path in its common hub's row (assign a singleton to any of its three incident hubs). Assume no path assigned to H is a singleton. Let s_H be the number of paths not assigned to H with H as a noncommon neighbor, d_H the direct hub degree of H, and t_v the number of H-centered path endpoints attached to another hub v. If
```
s_H+d_H ≤ 2,
Σ_(v adjacent to H among hubs) t_v ≤ 1,
t_v ≤ 2 for every other hub v not adjacent to H,
```
then this cut is ambiguous **provided the crossing graph has at least two components**. The component containing H has s_H+d_H row-zero sites and 1+Σ t_v row-one sites. Every other nontrivial column is a hub with its disjoint endpoint leaves. This is sufficient only; a failure to find this cut does not certify universality. The three-hub construction meets the condition without any singleton choices.

## Replay

Checks the explicit two-row witness for all 4,913 triples of path lengths from 2 to 18.
```js
let checked=0;
for(let a=2;a<=18;a++)for(let b=2;b<=18;b++)for(let c=2;c<=18;c++){
 const len=[a,b,c],R=[0,0,1],E=[];let n=3;
 for(let h=0;h<3;h++){
  const f=n;for(let i=0;i<len[h];i++,n++){R[n]=R[h];E.push([h,n]);if(i)E.push([n-1,n]);}
  E.push([f,(h+1)%3],[n-1,(h+2)%3]);
 }
 const P=Array.from({length:n},(_,i)=>i);
 function root(i){while(P[i]!==i)i=P[i];return i;}
 for(const [i,j] of E)if(R[i]!==R[j])P[root(i)]=root(j);
 if(P.filter((x,i)=>x===i).length<2)throw Error("only one column");
 const occ=new Uint8Array(2*n);
 for(let i=0;i<n;i++)if(++occ[R[i]*n+root(i)]>2)throw Error([a,b,c]);
 checked++;
}
if(checked!==4913)throw Error("census");
console.log(checked);
```
