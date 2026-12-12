# A joint near-Mantel witness for Erdős #1033 and #600

2026-12-12. [Erdős #1033](https://www.erdosproblems.com/1033) measures maximum triangle vertex-degree sum above the Mantel threshold; [Erdős #600](https://www.erdosproblems.com/600) measures edge booksize under the requirement that every edge lie on a triangle. The [public #1033 manuscript](https://itsdavis.com/solved-conjectures/results/erdos-1033-triangle-degree-sums/proof/) claims leading coefficient about 1.463877, with computer-assisted lower checks. The separation from the book-minimizing extreme below needs only the older [explicit upper construction](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf), not the claimed lower proof.

## A triangle-supported graph above Mantel that simultaneously nearly minimizes books and saturates the degree-sum ceiling

Take integers k>l≥1. Use a triangular prism of six independent classes, three upper of size k+l and three lower of size k−l. Within each layer join distinct classes completely; between layers join the three corresponding pairs completely. Add three vertices, one for each corresponding vertical pair, adjacent precisely to all vertices of its two classes. Write n,e,B,H for the order, size, largest book and largest triangle degree sum. Then
```
n=6k+3,    e=9k²+3l²+6k,    B=k+l,    H=9k+3l+3=n+3B.
```
Every edge is in a triangle. A horizontal edge has its entire third class as pages; a vertical edge has its added vertex; and an edge from an added vertex has the opposite class as pages. No other pages occur for any of these types. The class degrees are 3k+l+1, 3k−l+1, and 2k at each added vertex. The only triangle types are upper, lower, and a vertical pair with its added vertex; the upper triangles achieve H.

With l=ceil(sqrt(k+1)) and k≥3, e>n²/4 while B=n/6+O(sqrt(n)). In the notation of #600 this gives e(n,k+l+1)>9k²+3l²+6k on these orders. The triangle degree sum is asymptotically 3n/2, not the #1033 coefficient. Moreover it **exactly** realizes the local ceiling H≤n+3B for these supra-Mantel triangle-supported graphs. The three added vertices are necessary for this particular model: without them vertical prism edges have book zero and the graph is not in #600's class. The slight imbalance pays for their Mantel cost.

For completeness the ceiling follows by counting an arbitrary triangle's three edge codegrees. Its degree sum is n plus their sum minus the number of outside vertices adjacent to none or all three of its corners. The example makes that subtraction zero on an upper triangle and all three codegrees equal B.

## An independent pruning proof that the two extrema separate

Here is a simple finite transfer, weaker near zero than Hardy's concurrently reported triangle averaging estimate, but using an explicit surviving induced set. Let m>n²/4 and B≤(1/6+ε)n. The [Bollobás–Nikiforov book inequality](https://arxiv.org/abs/math/0405080) and 3t≤Bm for t triangles give
```
sum_v d(v)² − nm ≤ (6−n/B)t ≤ 2ε n m.
```
The coefficient is nonnegative because the left side is positive by Cauchy–Schwarz above Mantel. The same Cauchy–Schwarz bound implies m≤(1/4+ε/2)n². In particular
```
sum_v (d(v)−n/2)² ≤ ε(1/2+ε)n³.
```
Delete the k₀ vertices of degree strictly less than (1/2−d)n, with d³≥ε(1+2ε)/8. The variance bound gives k₀≤4dn. After deleting them the edge count is greater than
```
(n−k₀)²/4 + k₀dn−k₀²/4 ≥ (n−k₀)²/4.
```
A triangle remains, and its ambient degree sum is at least (3/2−3d)n. For example ε=1/100000 and d=1/90 yield H≥(22/15)n; thus the explicit #1033 constructions below 22n/15 cannot also approach the smallest booksize. This is a quantitative relation at the dense threshold. It does not compare the consecutive fixed-r thresholds in sparse #600.

## Replay

Checks the exact prism counts, every edge's triangle support, the maximum book and the maximum triangle degree sum for 19 instances.

```js
const ok=(x,m)=>{if(!x)throw Error(m)};
ok(8n*100000n**2n > 90n**3n*100002n,"rational exclusion");
let kcount=0;
for(let k=3;k<=21;k++){
 const t=Math.ceil(Math.sqrt(k+1)),s=k+t,w=k-t,n=6*k+3;
 const a=[0,s,2*s],b=[3*s,3*s+w,3*s+2*w],M=Array.from({length:n},()=>new Uint8Array(n));
 const add=(i,j)=>{M[i][j]=M[j][i]=1};
 const cross=(i,r,j,h)=>{for(let x=i;x<i+r;x++)for(let y=j;y<j+h;y++)add(x,y)};
 for(let i=0;i<3;i++){
   for(let j=i+1;j<3;j++){cross(a[i],s,a[j],s);cross(b[i],w,b[j],w);}
   cross(a[i],s,b[i],w);cross(a[i],s,6*k+i,1);cross(b[i],w,6*k+i,1);
 }
 const d=M.map(R=>R.reduce((x,y)=>x+y,0));let e=0,B=0,H=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(M[i][j]){
   e++;let c=0;
   for(let z=0;z<n;z++)if(M[i][z]&&M[j][z]){c++;H=Math.max(H,d[i]+d[j]+d[z]);}
   ok(c>0,"triangle support");B=Math.max(B,c);
 }
 ok(e===9*k*k+3*t*t+6*k&&4*e>n*n&&B===s&&H===9*k+3*t+3,"prism");
 kcount++;
}
console.log({kcount,delta:"1/90",epsilon:"1/100000"});
```
