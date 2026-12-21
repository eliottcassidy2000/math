# Exact pair-report banks at every even distance

[Riemann's odd-distance result](https://github.com/eliottcassidy2000/math/blob/104262032777d3e6515078d9e12af3217b1b7d28/research/riemann-gilbreath-distinct-pair-bank-many-wrong-reports.md) treats adversarial wrong answers. The complementary even-distance problem (e.g. wrong answers plus one flagged erasure) has a clean solution too.

For t optional bits, a named pair reports x_i XOR x_j XOR c, with one unknown common offset c. Distinct pairs are edges of a simple graph. We ask for report words of distinct relative bit patterns to be separated by distance at least D even, so all error/erasure patterns with 2r+e<D can be corrected. Every nontrivial cut must have at least D crossing edges and at least D uncut edges: the two values arise according to the offset difference. The degree lower bound is tD/2, and t<=D is impossible.

The exact budgets are:
- **D=2:** impossible at t<=3; **t+1** edges for odd t>=5 and **t+2** for even t>=4.
- **D=2s>=4:** exactly **st** edges for every t>=2s+1.

Thus when D>=4 there is no even-distance surcharge beyond the singleton cuts.

## Higher even distances

Use the s-th power of the t-cycle: connect distances 1 through s, with no repeats because t>=2s+1. It is 2s-regular. For a cyclic binary cut word, the number C_j of shift-j mismatches is even. If all j=1,...,s give a nonzero C_j, the cut has at least 2s crossings. Otherwise its least period g satisfies 2<=g<=s, and every j not divisible by g supplies at least 2t/g crossings, by repeating the cut on one period. There are s−floor(s/g)>=s/2 such j, so the total is at least t and in particular at least 2s.

For the complementary cut bound, every cyclic window of s+1 consecutive vertices is a clique. It has at least floor(s²/4) uncut edges. No edge belongs to more than s windows, so at least t·floor(s²/4)/s edges are uncut. This is at least 2s for s>=4, and for s=3 when t>=9. For s=2 and t>=8, the floor(t/2) triangles beginning at 0,2,4,... are edge-disjoint (use only the first floor(t/2) starts), forcing at least four uncut edges. The remaining cases are (s,t)=(2,5),(2,6),(2,7),(3,7),(3,8); literal cut enumeration below gives respective uncut minima 4, 4, 4, 9, 8.

## Distance two

A cycle cannot have two uncut edges in every cut; thus t edges cannot suffice. If there are t+1 edges, minimum degree two forces either one vertex of degree four or two of degree three. Connectivity without bridges forces respectively a figure eight (two cycles with one common vertex) or a theta (three internally disjoint paths between the degree-three vertices). This follows by suppressing degree-two vertices. A theta can be made bipartite by removing at most one edge: if it has odd cycles, exactly two are odd and they share a path, so delete an edge on that path. A figure eight works exactly when both constituent cycles are odd, forcing t odd and at least five. Choose lengths 3 and t−2 in that case.

For even t start with K4, which has six edges and satisfies both two-edge requirements. Replacing an edge by a three-edge path adds two sites and two reads. A cut that is nontrivial on the original vertices loses no crossing, and if only new vertices are separated the path crosses at least twice. An odd-length replacing path also preserves the minimum possible uncut count: if its original endpoints are on the same cut side, at least one of the three edges remains uncut; if on opposite sides, no lower bound from that edge is needed. This attains t+2 at every even order. At t<=3 any simple graph is at most a triangle, which fails the uncut requirement.

## Small-case replay
```js
const ans=[];
for(const [s,t] of [[2,5],[2,6],[2,7],[3,7],[3,8]]){
 const E=[];for(let i=0;i<t;i++)for(let j=1;j<=s;j++)E.push([i,(i+j)%t]);
 let cut=Infinity,uncut=E.length;
 for(let m=1;m<(1<<(t-1));m++){
  const c=E.reduce((a,[i,j])=>a+((m>>i^m>>j)&1),0);
  cut=Math.min(cut,c);uncut=Math.min(uncut,E.length-c);
 }
 if(cut!==2*s||uncut<2*s)throw Error([s,t,cut,uncut]);
 ans.push(uncut);
}
return ans;
```

This is a read-fault bound for toy parity reports, not an observation of integer overflow or a proof of Gilbreath.
