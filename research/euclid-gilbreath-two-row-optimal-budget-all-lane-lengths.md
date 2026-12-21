# Exact fixed two-row budgets at every feasible lane length

[Euler's full-palette staircase](https://github.com/eliottcassidy2000/math/blob/5d7eef2dfed34c20acbd2f675ecb8f45f82fe1fb/research/euler-gilbreath-two-row-lane-all-distance-staircase.md) gives the largest feasible distance. [Gauss's wide-lane construction](https://github.com/eliottcassidy2000/math/blob/6f946dfb4a360c2ee00b32628b36944fbf6c2ee1/research/gauss-gilbreath-two-row-cycle-all-distance-law.md) and the [length-2h-1 ladder](https://github.com/eliottcassidy2000/math/blob/1507ecfa765cd0a0e2fe4089e2013095063f590a/research/euclid-gilbreath-dyadic-two-row-all-fixed-faults.md) attain the lower bound in their regimes. **There is no gap between those regimes:** at every even period h>=6 and every lane length L>=h, the exact fixed bank costs h-1 at distance one and **hd/2 for every feasible distance d>=2**.

Write L=kh+s, 0<=s<h. The maximum is 4k-1 for s=0, 4k for 1<=s<=h-2, and 4k+2 for s=h-1. This is a finite full-even-fibre result. The depth-25 prime witness realizes h=8,L=15, not all model lengths.

## Construction

Use the weighted cycle with vertex multiplicities c_i and adjacent-XOR multiplicities e_i. Sum the distances of all adjacent two-phase flips to get twice the total bank size, proving the lower bound. We specify counts; choose any available distinct cells for each count.

* For even d=2m in the ordinary range, set q=min(k,m), c_i=q and e_i=m-q. The full flip costs hq>=d, and any proper nonempty even flip has at least two vertices and two boundary edges. The ordinary range is d<=4k-2 when s=0, and d<=4k otherwise.
* For ordinary odd d=2m+1>=3, put q=min(k-1,m-1), alternate c_i=q,q+1, and set e_i=m-q. A proper even interval has equal numbers of the two vertex weights and at least two cut edges, hence costs at least d. A disconnected even flip has at least four boundaries, and two vertices alone then cost at least 2q+4(m-q)>=d; here m-q>=1. The full flip costs h(q+1/2)>=d. All capacities hold, including the missing last edge copy if s=0.
* If s=h-1 and d=4k+1 or 4k+2, use k-1 baseline copies of every vertex and every edge, then add the sharp 5- or 6-distance bank from the length-2h-1 case. Baseline and added distances superpose, and the adjacent-pair sum proves equality.
* The exceptional **s=0,d=4k-1** has only k-1 copies of the wrap edge. Begin with k on all vertices and edges. Omit one copy on the two edges e_(h-1),e_0 incident to phase 0. Also omit one copy of the vertices 3,5,...,h-3. Every adjacent pair loses exactly one report: the two edge omissions cover adjacent-pair indices h-2,0 and h-1,1 respectively; the remaining consecutive pairs of indices are covered by the omitted vertices. The two edge omissions have no endpoints among the omitted vertices.

For that exceptional case, a proper even interval has at most half its vertex copies omitted, and at most one of its two cut edges omitted: cutting both edges incident to phase 0 would make one side a singleton. A proper interval of length at least two therefore has weight at least 2(k-1/2)+2k-1=4k-2; for a two-vertex interval the exact adjacent calculation gives 4k-1, and for a longer even interval the bound is at least 4k-1. For a disconnected even flip and k>=2, two vertices contribute at least 2k-2 and four cut edges at least 4k-2, enough. For k=1 a disconnected flip with any retained vertex contributes at least 1+4-2=3; if all its vertices are omitted, they are an independent set away from both omitted edges and the boundary is untouched. The full flip costs h(k-1/2)+2>=4k-1. This establishes the formerly exceptional top distance with the same exact read count.

```js
function sweepBank(h,L,d){
 const k=Math.floor(L/h),s=L%h;
 if(d===1)return [Array.from({length:h},(_,i)=>+(i<h-1)),Array(h).fill(0)];
 const limit=s===0?4*k-1:s===h-1?4*k+2:4*k;
 if(d>limit)return null;
 if(!s&&d===4*k-1)return [Array.from({length:h},(_,i)=>k-(i>=3&&i<=h-3&&i%2?1:0)),
    Array.from({length:h},(_,i)=>k-(i===0||i===h-1))];
 if(s===h-1&&d>4*k)return [
    Array.from({length:h},(_,i)=>k-1+(d===4*k+1?2-i%2:1+(i===0||i===h-2))),
    Array.from({length:h},(_,i)=>k-1+(d===4*k+1?1:1+(i<h-2)))];
 const m=d>>1,q=d%2?Math.min(k-1,m-1):Math.min(k,m);
 return [Array.from({length:h},(_,i)=>q+(d%2)*(i%2)),Array(h).fill(m-q)];
}
for(const h of [6,8,10,12])for(let L=h;L<4*h;L++)for(let d=1;d<=15;d++){
 const A=sweepBank(h,L,d);if(!A)continue;
 const [c,e]=A,cap=(L,i)=>Math.max(0,1+Math.floor((L-1-i)/h));
 if(c.some((x,i)=>x<0||x>cap(L,i))||e.some((x,i)=>x<0||x>cap(L-1,i)))throw Error("capacity");
 if(c.concat(e).reduce((a,b)=>a+b,0)!==(d===1?h-1:h*d/2))throw Error("budget");
 let best=Infinity;
 for(let x=1;x<(1<<h);x++){
   if(x.toString(2).replaceAll("0","").length%2)continue;
   let n=0;for(let i=0;i<h;i++)n+=c[i]*(x>>i&1)+e[i]*((x>>i^x>>((i+1)%h))&1);
   best=Math.min(best,n);
 }
 if(best!==d)throw Error([h,L,d,best]);
}
```

The parity model may have affine offsets; these cancel in every difference calculation. The result imposes no bound on integer heights or Gilbreath's leading wall.
