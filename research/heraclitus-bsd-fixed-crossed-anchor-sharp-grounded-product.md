# The exact grounded-product cost of repairing crossed anchors

Take k roots and m leaves, with 2 ≤ d ≤ k ≤ m. Keep the full crossed anchor bank: choose d anchor roots and d anchor leaves, read every leaf pair at each anchor root and every root pair at each anchor leaf. Let r=k−d, c=m−d, and N=rc. If N>0, every extension using distinct mixed triangles to attain switching distance d needs at least

    ceil(d(N+1)/2) extra reads.

This bound is **exact** in the cases below. They extend [Neményi’s prism and torus cases](https://github.com/eliottcassidy2000/math/blob/ce9f2f7a94123ad0e894c526e385b36627313e40/research/nemenyi-bsd-crossed-anchor-exact-higher-distance-rook-repair.md) to wider cubic boards and higher degrees, building on [Weil's distance-two snake](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md).

* d=3 if one residual dimension is even and at least two, and the other is at least four.
* d=a+b whenever there exist a- and b-regular, respectively a- and b-edge-connected simple graphs on r and c vertices, with a,b≥1. For d=4 this includes **all** r,c≥3 by taking two cycles. More generally a,b≥2, a≤r−1, b≤c−1, ar and bc both even suffice by the cycle-plus-antipodes graphs in the [Harary repair note](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md). The project here uses the product rather than independent per-root repairs.

For example, at k=m=8,d=4 the fixed bank needs exactly 34 extras, not the 40 extras in independent per-root repair. At k=m=9,d=3 it needs 56 extras. These are exact prices for *keeping* the original crossed-anchor bank. The [unrestricted distance-two optimum](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md) and the [redistributed wide-shore results](https://github.com/eliottcassidy2000/math/blob/e17e947caf22d8321fad1cc4516333cdc81c7ee7/research/hadamard-bsd-mixed-bank-all-distances-wide-shores.md) have a different feasible set. The later [all-rectangles exact unrestricted result](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) therefore does not settle the fixed-bank premium.

## Exact reduction, including errors in the retained bank

Work over F₂ and switch the star at an anchor root a to zero. In any difference word of weight below d, the full crossed-anchor bank forces **every edge bit except the nonanchor-by-nonanchor crosses to be zero**, as follows.

1. For two anchor roots b,b', put v_j on the true triangle bb'j. For any two leaves i,j, XOR b i j and b' i j to get v_i+v_j; at each anchor leaf h the report bb'h is v_h. These disjoint raw groups give cut observations on K_m with a ground vertex joined to d leaves. That graph has mincut d: a proper nontrivial leaf cut pays at least m−1≥d if m>d, and if m=d the graph is K_(m+1). The whole leaf shore has a cut of size d. Thus all v_j vanish. Applying this to pairs a,b in the a-gauge forces every cross bit at an anchor root to vanish. Applying it to b,b' then kills every anchor-root pair edge. Every leaf-edge bit is recorded identically at all d anchor roots, so all leaf-edge bits vanish as well.
2. For a nonanchor root b, the d² observations a' b h with a' an anchor root and h an anchor leaf are the cut bits of the complete bipartite K_(d,d) on potentials v_(a'b) (the root edge) and u_(bh) (the cross edge). The v_(ab) potential is zero in the a-gauge. The graph has mincut d, so all these potentials vanish. The remaining root edges b b' between nonanchor roots are read identically at d anchor leaves, and vanish as well.

The only free bits are the N cross cells of an r×c grid. Every added mixed triangle is now constant zero, a unary read of a cell, or the XOR of two cells in the same row or column. Think of unary reads as edges to ground *. An arbitrary nonzero assignment to these cells with all other edge bits zero is a valid nonswitch in the a-gauge and has no nonzero base observations. Consequently a repair is sufficient and necessary exactly when its residual multigraph on N+1 vertices has edge connectivity ≥d. All N+1 vertices need degree at least d, giving the lower bound. Every ordinary rook edge is one available triangle; every ground incidence at (b,i) can use a distinct anchor root a' in a' b i. These unary reads were not in the original bank (i is a nonanchor leaf). Up to d parallel ground edges at a cell are therefore legal.

## Construct the extremal residual graphs

**Product rule.** Take the Cartesian product of the two shore graphs above. It is d-regular. If a cut splits at least one row and one column, the horizontal and vertical families pay at least b and a respectively. If it only splits rows then every column is monochromatic and all r rows split; the cut pays at least rb≥a+b, using a≤r−1 and b≥1. The other case is symmetric. Thus the product is d-edge-connected.

**Cubic rule.** On r even rows, put a cycle on the c≥4 columns of each row. In each column match the rows, alternating between the matchings (0,1),(2,3),… and (1,2),(3,4),…,(r−1,0). Both matchings appear at least twice. A cut that splits two rows pays at least four horizontal edges. If there is exactly one split row and a cut of size at most two, it would already spend both edges inside that row and pay no vertical edges. All other rows must have the same sign because removing the split row from the alternating row cycle leaves a connected path (for r=2 there is only one other row). Its matches then force the split row constant, a contradiction. Finally a nontrivial cut of whole rows crosses at least two links of the alternating row cycle, each appearing twice or more; for r=2 it crosses all c columns. This proves cubic edge connectivity three.

**Insert ground.** Replace floor(d/2) original edges by length-two routes through the same new vertex *. For odd d add one additional edge from * to any grid vertex. A cut dividing the old vertices crosses at least one new edge for each original crossing edge, so still pays at least d. The only other nontrivial cut isolates *, of degree d. Adding the ground increased the d-regular old edge count by exactly ceil(d/2); the resulting edge total meets the lower bound. Parallel ground ports use distinct measurements as above. In the displayed constructions the distance is exactly d by the cut isolating * (set every free cross bit to one).

This is the fixed-base version of the [rook-cycle distinction](https://github.com/eliottcassidy2000/math/blob/6c5f6c9f3fc89846c3684928c788ec38832e1e1d/research/lagrange-bsd-mixed-rook-cycle-criterion-distance-two.md): plain edge connectivity is sufficient only **after** the retained bank kills the shoreline cycle directions. It improves on [paired rounding](https://github.com/eliottcassidy2000/math/blob/b2b84882ff250641b89da5ec3a788deeb492e516/research/erdos-bsd-mixed-bank-paired-repair-rounding.md) in its covered ranges. In the BSD atlas analogy this is a comparison of two *marked* data sources; the same-shore cancellation is an exact finite elimination, not an arithmetic height bound. Using the existing trimmed quaternionic labels retains the volume gap.

## Exact replay

The three checks give [extra reads, total reads, checks] = [14,107,5671], [20,188,511], [34,258,65535]. The first enumerates all two-erasure subsets of the entire bank and checks full switching rank. The last two enumerate all nonzero free-cell cuts of the d=4 grounded torus.

```js
const got=(()=>{
function cycles(m){
 let C=[], s=Math.floor((m-1)/2), mod=(x,n)=>(x+n)%n;
 if(m%2){for(let a=0;a<s;a++){let L=[m-1,a];for(let i=1;i<s;i++)L.push(mod(a-i,2*s),mod(a+i,2*s));L.push(mod(a-s,2*s));C.push(L);}}
 else{let n=m-1;for(let a=0;a<s;a++){let u=a,L=[n,u];for(let i=0;i<n-1;i++){u=mod((2*a+1-i%2)-u,n);L.push(u);}C.push(L);}}
 return C;
}
function rook2(r,c){
 let L=[];for(let i=0;i<r;i++)for(let j=0;j<c;j++)L.push(i*c+(i%2?c-1-j:j));
 let s=r*c;L.unshift(s);return L.map((u,j)=>[u,L[(j+1)%L.length]]);
}
function rook3(r,c){
 let E=[];for(let i=0;i<r;i++)for(let j=0;j<c;j++)E.push([i*c+j,i*c+((j+1)%c)]);
 for(let j=0;j<c;j++)for(let i=0;i<r;i+=2)E.push([((i+(j%2))%r)*c+j,((i+1+(j%2))%r)*c+j]);
 let [u,v]=E.shift(),s=r*c;E.push([s,u],[s,v],[s,2]);return E;
}

function torus(r,c) {
 let E=[];
 for(let i=0;i<r;i++)for(let j=0;j<c;j++) {
 let v=i*c+j;E.push([v,i*c+((j+1)%c)]);E.push([v,((i+1)%r)*c+j]);
 }
 let s=r*c;
 for(let [u,v] of E.splice(0,2))E.push([s,u],[s,v]);
 return E;
}
function run(k,m,d){
 let r=k-d,c=m-d,n=k+m,t=r*c,tri=[];
 for(let a=0;a<d;a++) for(let i=k;i<n;i++)for(let j=i+1;j<n;j++)tri.push([a,i,j]);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)for(let a=k;a<k+d;a++)tri.push([i,j,a]);
 let E=d===3?rook3(r,c):torus(r,c),use=new Map();
 for(let [u,v] of E){
  if(u===t||v===t){let y=u===t?v:u, a=use.get(y)||0;use.set(y,a+1);tri.push([a,d+Math.floor(y/c),k+d+y%c]);continue;}
  let i=d+Math.floor(u/c),j=d+Math.floor(v/c),x=k+d+u%c,y=k+d+v%c;
  if(i===j)tri.push([i,Math.min(x,y),Math.max(x,y)]);
  else if(x===y)tri.push([Math.min(i,j),Math.max(i,j),x]);
  else throw Error("non-rook");
 }
 if(new Set(tri.map(x=>x.join())).size!==tri.length)throw Error("reuse");
 let j=0,F={};for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)F[a+","+b]=1n<<BigInt(j++);
 let f=(a,b)=>F[a+","+b]||0n,Q=tri.map(([a,b,c])=>f(a,b)^f(a,c)^f(b,c)),count=0;
 function check(from,left,V){if(left){for(let h=from;h<=Q.length-left;h++){V.add(h);check(h+1,left-1,V);V.delete(h);}return;}
  let B=new Array(j).fill(0n),rank=0;for(let h=0;h<Q.length;h++)if(!V.has(h)){let x=Q[h];for(let p=j-1;p>=0&&x;p--)if(x>>BigInt(p)&1n){if(B[p])x^=B[p];else{B[p]=x;rank++;break;}}}
  if(rank!==j)throw Error("short rank");count++;
 }
 if(d===3)check(0,d-1,new Set());
 else{
  for(let u=1;u<1<<t;u++){
   if(E.reduce((a,[v,w])=>a+(((u>>v)^(u>>w))&1),0)<d)throw Error("cut");count++;
  }
 }
 return [E.length,tri.length,count];
}
return [run(5,7,3),run(7,7,4),run(8,8,4)];})();
if(JSON.stringify(got)!=="[[14,107,5671],[20,188,511],[34,258,65535]]")throw Error(JSON.stringify(got));
```

## Removing one matching cures the odd-side parity defect

The ordinary product criterion does not cover a d=6 repair on a hidden 4×5 board: splitting d between the two shore-degree budgets forces 3+3, and a cubic graph on five vertices is impossible. Nevertheless the degree lower bound **is exact: 63 added reads**. More generally take r even and c odd, let a,b be odd, 3≤a≤r−1 and 3≤b≤c−2, and d=a+b. Also allow (r,a)=(2,1). Then the fixed repair costs d(rc+1)/2.

On the even shore take the ((a−1)/2)-th power of the r-cycle plus its antipodal perfect matching. The cycle-power part alone has edge connectivity a−1 (when a=1 use the empty two-vertex graph and the trivial ≥0 bound); the full graph has edge connectivity a. On the odd shore take the almost-b-regular b-edge-connected Harary graph from the cited repair note: all column vertices have degree b except a special column of degree b+1. Form the product but **suppress the antipodal matching only in that special column**. The r special cells lose their surplus edge; all cells now have degree d. This is not a regular Cartesian product, and the degree lower bound alone would not certify its cuts.

To check cuts, a split row has ≥b horizontal edges, and a split ordinary column ≥a vertical edges. If both occur, the cut pays d. If all rows are monochromatic, a nontrivial cut splits all columns and pays at least a(c−1)≥a+b because b≤c−2. If all columns are monochromatic, a nontrivial cut splits all rows, paying rb≥a+b because a≤r−1. The remaining case has only the special column split. If its ordinary columns include both colors then every row is split so again the horizontal family suffices. Otherwise all ordinary columns have the same color and a split row isolates the special cell; that row pays b+1, and the special column pays at least a−1 from the surviving cycle-power factor. Thus the new d-regular graph is d-edge-connected. Insert ground by replacing d/2 edges as above. This covers an infinite one-odd-shore parity family that the regular [Lagrange product construction](https://github.com/eliottcassidy2000/math/blob/5bed05cfa2127fecee34b3f5acf4097fb6a89189/research/lagrange-bsd-grounded-rook-repair-prisms-and-products.md) misses. [Weil's later result](https://github.com/eliottcassidy2000/math/blob/67ec3a6d55fc7b117b6c77971ef1c93aa88062c3/research/weil-bsd-fixed-crossed-anchor-exact-distance-three.md) now prices d=3 on all rectangles; the new parity transfer is for even d≥4.

In particular on two hidden rows the sparse formula of Lagrange applies for d>c, the regular product applies for d≤c if c is even or d is odd (d=2 uses the original snake), and the matching-suppression construction handles the remaining even d with odd c. Thus the fixed-bank repair on **two hidden rows** is completely priced across d≥2. In the odd-c, even-d branch d≥4, exactly d(2c+1)/2 extra reads suffice; that was the parity hole between the old product and sparse formulas.

The following independent minimum-cut replay checks 240 parameter quadruples and the 63-read example.

```js
const got=(()=>{
function repair(r,c,a,b){
 const E=[],N=r*c,t=c>>1;
 const delta=(n,i,j)=>Math.min(j-i,n+i-j);
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let h=0;h<c;h++)
   if(delta(r,i,j)<=(a-1)/2 || (j-i===r/2 && h!==t))E.push([i*c+h,j*c+h]);
 for(let i=0;i<c;i++)for(let j=i+1;j<c;j++)for(let h=0;h<r;h++)
   if(delta(c,i,j)<=(b-1)/2 || (j-i===t && i<=t))E.push([h*c+i,h*c+j]);
 const D=new Int32Array(N);
 for(let [u,v] of E){D[u]++;D[v]++;}
 if(D.some(x=>x!==a+b))throw Error("degree");
 for(let [u,v] of E.splice(0,(a+b)/2))E.push([N,u],[N,v]);
 return E;
}
function mincut(N,E){
 const A=Array.from({length:N},()=>Array(N).fill(0));for(let [a,b] of E){A[a][b]++;A[b][a]++;}
 let active=Array.from({length:N},(_,i)=>i), ans=Infinity;
 while(active.length>1){let w=new Int32Array(N),t=new Set(),p=-1;
  for(let i=0;i<active.length;i++){let v=-1;for(let u of active)if(!t.has(u)&&(v<0||w[u]>w[v]))v=u;
    if(i===active.length-1){ans=Math.min(ans,w[v]);for(let u of active)if(u!==p&&u!==v){A[u][p]+=A[u][v];A[p][u]=A[u][p];}active=active.filter(u=>u!==v);}
    else{t.add(v);for(let u of active)if(!t.has(u))w[u]+=A[v][u];p=v;}
  }
 }
 return ans;
}
let n=0;for(let r=2;r<=12;r+=2)for(let c=5;c<=13;c+=2)for(let a=r===2?1:3;a<r;a+=2)for(let b=3;b<=c-2;b+=2){
 const d=a+b,N=r*c,E=repair(r,c,a,b);
 if(mincut(N+1,E)!==d||E.length!==Math.ceil(d*(N+1)/2))throw Error([r,c,a,b]);n++;
}
return [n,repair(4,5,3,3).length];
})();
if(JSON.stringify(got)!=="[240,63]")throw Error(JSON.stringify(got));
```
