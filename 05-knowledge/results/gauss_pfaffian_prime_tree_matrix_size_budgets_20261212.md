# Exact matrix-size budgets for prime-tree Pfaffian reads

[Fermat's prime-tree channel](https://github.com/eliottcassidy2000/math/commit/07ef7d8b627cda061a9031c6260af204fbace27d) programs any parity of independent prime-quotient reversal bits as a signed Pfaffian. Here we charge the number of vertices in each queried principal submatrix (and permit a fixed orientation anchor as in that result). We get an exact physical-size law, and a sharp footprint tradeoff for 12 bits and one wrong report:

| Maximum matrix order per report | Minimum number of fixed reports | Least total queried vertices, attained at that minimum |
| ---: | ---: | ---: |
| 2 | 36 | 72 |
| 4 | 20 | 72 |
| 6 | 17 | 72 |

The 17-report bank meets the Hamming lower bound without requiring any large matrix. The 36 reports can use distinct physical submatrices.

## Exact footprint of one parity

Let S be the selected original leaves (before adding a root marker if needed), p_v the parity of selected leaves under node v, and r_v the number of its odd children. The local prime coefficient is σ_v=binom(r_v,2) mod 2. The pair (p_v,σ_v) specifies r_v modulo four, so r_v≥p_v+2σ_v. Counting odd children over all nodes telescopes:

    |S| = p_root + sum_(internal v)(r_v−p_v)
        ≥ p_root + 2 sum_v σ_v.

Equality is always possible, including in uneven trees with prime arities greater than three: propagate p_root downward, prescribing exactly p_v+2σ_v odd children at each node. This needs at most three children; every prime node has at least three. With root parity zero, the minimum actual principal-matrix order is exactly **2w** for a parity of weight w. Root parity one uses at least 2w+1 original leaves and then also needs the root marker. A fixed anchor's coefficient can be kept zero because it only changes a known sign and cannot reduce the lower bound.

## Caps two and four

A one-error-correcting binary bank must have distance at least three, so each one-coordinate change affects at least three reports. Thus every bank on k independent bits costs at least 6k total selected vertices. A size-two read can have only weight one, so 3k reports are necessary and sufficient. Each bit has three distinct physical two-leaf observations: take one leaf in each of the three pairs of any three children at its node. Their parities all read that bit alone.

For matrix order at most four every report has coefficient weight at most two. Add a dummy zero bit. Regard a two-bit report as an edge on its two bits, and a one-bit report as an edge to the dummy. The code distance is exactly the edge connectivity of this rooted multigraph, since differences of inputs yield all nontrivial cuts up to complement. Thus every vertex, including the dummy, must have degree at least three, forcing at least ceil(3(k+1)/2) reports. For k≥3 this number is attainable by a simple graph. On an even number of vertices take the cycle plus its antipodal matching: a cut crossing exactly two cycle edges is an interval cut, and the matching crosses it as well. For odd order, subdivide a cycle edge in the preceding even construction and add an edge from the new vertex to a third old vertex. A cut that splits old vertices cannot shrink by subdivision; otherwise it cuts three edges incident to the new vertex. At k=12 choose the degree-four old vertex as the dummy. Every free vertex has degree exactly three, so the 20 reports meet the total-size bound as well.

## Six-by-six reads attain 17

The Hamming bound excludes 16 reports since 2^12·17>2^16. To achieve 17 use a five-row parity-check matrix whose columns, written as five-bit integers, are

    9,4,1,16,3,2,7,12,11,29,13,20,5,19,31,23,21.

These columns are nonzero and distinct, ruling out codewords of weight one or two. Encode each basis change by the indicator of one triple of columns with XOR zero, with zero-based column indices:

    (0,7,12)  (0,5,8)   (3,12,16) (5,15,16)
    (2,7,10)  (1,3,11)  (0,1,10)  (6,11,13)
    (4,11,15) (6,7,8)   (5,9,14)  (3,9,10).

The 12 indicators are independent (the code replay also checks this directly via nonzero distance for every input difference). Every report column is in at most three triples, so its parity has a physical six-leaf realization. Since every basis change has weight exactly three, the total footprint is 72. The actual footprint mix is six order-six reads, seven order-four reads, and four order-two reads. No decoder efficiency assumption is needed; a syndrome identifies any one erroneous slot.

The statements concern fixed exact signed reads in a known prime-only determinant fiber. They do not assert a corresponding footprint bound for arbitrary transitive quotients or a construction of an arithmetic shtuka.

## Replay

Checks 16,384 coefficient/parity footprints and 299,008 literal Pfaffians on the 27-leaf ternary tree, and enumerates the entire distance table against the zero word for all three linear banks.

```js
const H=[9,4,1,16,3,2,7,12,11,29,13,20,5,19,31,23,21];
const T=[[0,7,12],[0,5,8],[3,12,16],[5,15,16],[2,7,10],[1,3,11],
 [0,1,10],[6,11,13],[4,11,15],[6,7,8],[5,9,14],[3,9,10]];
const pop=x=>{let j=0;while(x){x&=x-1;j++;}return j;};
if(new Set(H).size!==17||H.includes(0)||T.some(a=>a.reduce((v,i)=>v^H[i],0)))throw Error("parity check");
const B17=H.map((_,i)=>T.reduce((v,a,j)=>v|(a.includes(i)?1<<j:0),0));
const G=[];
for(let i=0;i<12;i++)if(i!==0)G.push([i,(i+1)%12]);
for(let i=0;i<6;i++)G.push([i,i+6]);
G.push([0,12],[12,1],[12,2]); // Anchor 2, whose degree is 4.
const index=x=>x===2?0:1<<(x<2?x:x-1);
const B20=G.map(([i,j])=>index(i)^index(j));
const B36=Array.from({length:12},(_,i)=>[1<<i,1<<i,1<<i]).flat();
for(const [R,c] of [[B17,3],[B20,2],[B36,1]]){
 if(Math.max(...R.map(pop))!==c||R.reduce((z,x)=>z+2*pop(x),0)!==72)throw Error("size");
 let min=R.length;
 for(let v=1;v<4096;v++)min=Math.min(min,R.reduce((z,r)=>z+(pop(r&v)&1),0));
 if(min!==3)throw Error("code distance");
}
let leaf=0, n=0;const chart=[];
function tree(d,a=[]){
 if(!d){const l=leaf++;chart[l]=a;return {l};}
 const j=n++;return {j,c:Array.from({length:3},(_,i)=>tree(d-1,[...a,[j,i]]))};
}
const root=tree(3);
function choose(v,h,p){
 if(!v.c)return p?[v.l]:[];
 const r=p+2*(h>>v.j&1);
 return v.c.flatMap((w,i)=>choose(w,h,+(i<r)));
}
function singleton(v,target,turn){
 if(v.j===target){const pair=[[0,1],[1,2],[2,0]][turn];
  return pair.flatMap(i=>choose(v.c[i],0,1));}
 if(!v.c)return [];
 return v.c.flatMap(w=>singleton(w,target,turn));
}
function pf(U,S){
 if(!U.length)return 1;
 let z=0;for(let i=1;i<U.length;i++)
  z+=(i%2?1:-1)*S(U[0],U[i])*pf(U.filter((_,k)=>k&&k!==i),S);
 return z;
}
const sign=(u,v,m)=>{
 for(let k=0;k<3;k++){
  const [i,a]=chart[u][k],b=chart[v][k][1];
  if(a!==b)return ((b-a+3)%3===1?1:-1)*(m>>(i-1)&1?-1:1);
 }
 throw Error("diagonal");
};
let checks=0;
for(let h=0;h<(1<<13);h++)for(let p=0;p<2;p++)
 if(choose(root,h,p).length!==2*pop(h)+p)throw Error("support");
for(const B of [B17,B20,B36])for(const [i,r] of B.entries()){
 const U=B===B36?singleton(root,1+Math.log2(r),i%3):choose(root,r<<1,0), p0=pf(U,(u,v)=>sign(u,v,0));
 for(let m=0;m<4096;m++){
  if(pf(U,(u,v)=>sign(u,v,m))!==p0*(pop(r&m)%2?-1:1))throw Error("literal Pfaffian");
  checks++;
 }
}
console.log({supportPatterns:16384,checks,footprints:B17.map(r=>2*pop(r))});
```
