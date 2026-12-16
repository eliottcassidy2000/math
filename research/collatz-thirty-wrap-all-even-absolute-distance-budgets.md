# The even distances complete the fixed 30-wrap absolute-incidence profile

For the fixed ten-bit board, the exact unlimited-mask-multiplicity minimum is
* 10 at distance 1, 11 at distance 2;
* ceil(37d/8) at every even d >= 4;
* ceil((37d+5)/8) at every odd d >= 3, by the [odd surcharge argument](https://github.com/eliottcassidy2000/math/blob/99833cb142b2863c6d2b06982746f38b19a32079/research/collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md).

New literal witnesses on the original board: **11, 19, 28, 47** distinct products at distances **2, 4, 6, 10**, with respective square radii **21792, 21721, 22297, 22445**. The replay also constructs sharp literal banks at every even distance through 64 (296 products at radius 89443). The wrap cap applies to the chosen products, not to every cell of the square. This is the absolute code on all ten-bit inputs, not a statement about raw rival classification, canonical shifted merger phases, or Collatz descent.

## Lower and upper bounds

A positive distance requires an injective map on ten bits. Ten rows, if injective, map onto the full ten-bit cube and therefore cannot attain distance two. The [18-cut weights](https://github.com/eliottcassidy2000/math/blob/803beae380de4c90457404e17989bf9c8524383f/research/collatz-thirty-wrap-absolute-literal-distance-eight-increment.md) give 8n >= 37d on every available mask. Distance one is achieved by choosing a row basis of the verified distance-two witness.

For the even upper bound use the four residues starting at d=4,6,8,10. The d=10 seed matters: an 11-row d=2 seed plus a d=8 increment would take 48 rather than 47 rows. Adding the known 37-row increment raises distance by at least eight and cost by exactly 37. The dual bound forces optimality in each residue. Literal iteration is different: enumerate the finite product pool and assign new factors to the full multiset. The explicit replay below does so, rather than reusing cells.

```js
const orders=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], palette=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512], weights=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const bases=new Map([[2,[[5,1],[9,1],[18,1],[530,1],[258,1],[386,1],[4,1],[584,1],[144,1],[48,1],[96,1]]],[4,[[257,1],[3,2],[5,1],[530,1],[386,1],[36,2],[260,1],[8,1],[520,1],[72,1],[584,1],[144,1],[208,1],[48,1],[96,1],[128,1],[768,1]]],[6,[[1,2],[3,2],[5,1],[9,1],[10,1],[530,1],[386,2],[36,3],[260,2],[520,1],[72,1],[584,2],[208,3],[48,2],[32,1],[128,1],[768,2]]],[8,[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]]],[10,[[1,1],[257,1],[3,3],[5,3],[9,2],[2,1],[10,1],[530,1],[386,4],[36,5],[260,2],[8,2],[520,2],[72,1],[584,4],[144,1],[208,4],[48,4],[96,1],[128,1],[768,3]]]]);
const parity=x=>{x^=x>>8; x^=x>>4; x^=x>>2; x^=x>>1; return x&1;};
const at=p=>orders.reduce((s,m,i)=>s|((p%(m+12)^p%m)&1)<<i,0);
const pool=new Map();
for(const m of orders)for(let j=1;j<=30;j++)for(let p=j*m;p<j*(m+12)&&p<31*Math.min(...orders);p++){
 const a=at(p);
 if(!pool.has(a))pool.set(a,new Set());
 pool.get(a).add(p);
}
if(pool.size!==palette.length||palette.some(a=>!pool.has(a))||
 weights.reduce((s,[v,w])=>s+w,0)!==37||
 palette.some(a=>weights.reduce((s,[v,w])=>s+w*parity(a&v),0)>8))
 throw Error("bad lower certificate");
const increment=new Map(bases.get(8)), factors=new Map();
for(const [a,S] of pool){
 const z=[];
 for(const p of S){let x=Math.floor(Math.sqrt(p));while(p%x!==0)x--;z.push([x,p/x,a]);}
 z.sort((u,v)=>u[1]-v[1]||u[0]-v[0]);factors.set(a,z);
}
const report=[];
for(let d=2;d<=64;d+=2){
 const b=d<=10?d:(d%8===2?10:d%8||8);
 const counts=new Map(bases.get(b));
 for(const [a,n] of increment)counts.set(a,(counts.get(a)??0)+(d-b)*n/8);
 const cells=[...counts].flatMap(([a,n])=>{
   const rows=factors.get(a);if(rows.length<n)throw Error("product stock");
   return rows.slice(0,n);
 });
 const N=d===2?11:Math.ceil(37*d/8);
 if(cells.length!==N||new Set(cells.map(([x,y])=>x*y)).size!==N)throw Error("length or reread");
 if(cells.some(([x,y,a])=>at(x*y)!==a))throw Error("mask");
 let md=N;
 for(let v=1;v<1024;v++)md=Math.min(md,cells.reduce((s,[x,y,a])=>s+parity(v&a),0));
 if(md!==d)throw Error("distance");
 report.push([d,N,Math.max(...cells.map(z=>z[1]))]);
}
console.log(report);
```

Even targets do not carry the odd parity surcharge. The two exceptional small targets instead see the ambient ten-bit dimension. The first increment in the residue class 2 modulo 8 actually removes that exceptional one-row overhead.
