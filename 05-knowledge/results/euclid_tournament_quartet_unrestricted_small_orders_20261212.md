# Unrestricted noiseless signed quartet minima at m=7,8,9,10,12

Following the [affine relay result](https://github.com/eliottcassidy2000/math/commit/4154ee88cd03adbfda9ed9115a6dd98769806aeb), here are exact minima without any chart architecture, in the same transitive order promise (all-one determinant fiber, comparisons up to reversal):

    m nonroot labels       7   8   9  10  12
    minimum reports       17  23  29  37  54

Together with [Gauss](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0), this gives every minimum for m=5..12. The m=10 value was also obtained independently by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797077193176109), with a different component shape.

## Lower bounds

Use Gauss's criterion: a proper nonempty union of reader components, viewed as a graph of comparison edges on the original m labels, cannot be a permutation graph. Every graph with at most four edges is a permutation graph, and the only five-edge obstruction is a pentagon with optional isolated vertices (Gauss's exact small check). Thus the number of components is at most floor(N/5) for N=binom(m,2), proving the bounds at 7,8,9. A connected reader needs N-1, which is no better here.

At m=10, nine components would all be pentagons, incompatible with odd degrees in K10. At m=12, thirteen components would have twelve pentagons and one six-edge component. The pentagons contribute only even degree; every one of the twelve labels must then have odd degree in the remaining component. A six-edge connected graph has at most seven nonisolated labels. This is impossible, so m=12 needs at least 66-12=54 reports. This is the small-order parity argument underlying the stronger unrestricted even-order lower bound.

## Upper bounds and reproducible certificate

The recipe below gives explicit edge partitions of each K_m; letters a,b denote labels 10,11. Each part is connected as a comparison subgraph, so select any spanning tree of its line graph (one report per adjacent-comparison pair) and use no cross-component reports. The verifier rules out every proper union up to complement, with 2,259 union checks in total.

For a permutation graph, both it and its complement can be transitively oriented according to the same first order. In any transitive orientation an induced two-edge path must have both arrows into its center or both out. Use one binary orientation per edge and impose these equalities along induced paths. If the parity constraints are inconsistent on a graph or its complement, it cannot be a permutation graph. This is a sufficient obstruction, not a general permutation-graph recognition claim. Every proper union in the printed examples has this obstruction.

```js
const banks={
 "7": [
  "01 04 12 23 34",
  "02 06 15 16 25",
  "03 05 36 45 46",
  "13 14 24 26 35 56"
 ],
 "8": [
  "01 04 12 23 34",
  "02 06 15 16 25",
  "03 05 13 17 57",
  "24 26 35 36 45",
  "07 14 27 37 46 47 56 67"
 ],
 "9": [
  "01 05 12 23 34 45",
  "02 03 13 16 26",
  "04 06 14 15 56",
  "07 08 24 27 48",
  "36 38 46 47 78",
  "17 18 35 37 58",
  "25 28 57 67 68"
 ],
 "10": [
  "01 04 12 23 34",
  "15 17 26 27 56",
  "02 03 28 39 89",
  "16 18 45 46 58",
  "13 19 37 67 69",
  "05 09 47 49 57",
  "35 38 59 78 79",
  "06 07 08 14 24 25 29 36 48 68"
 ],
 "12": [
  "01 04 12 23 34",
  "08 09 69 6a 8a",
  "29 2b 4a 4b 9a",
  "15 16 25 28 68",
  "05 0b 18 1b 58",
  "03 06 38 67 78",
  "35 37 5a 7b ab",
  "17 19 57 5b 9b",
  "36 39 45 49 56",
  "07 0a 24 2a 47",
  "13 14 3b 46 6b",
  "02 1a 26 27 3a 48 59 79 7a 89 8b"
 ]
};
for(const [s,parts] of Object.entries(banks)){
 const m=+s,E=[],I=Array.from({length:m},()=>[]);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)I[i][j]=I[j][i]=E.push([i,j])-1;
 const bit=i=>1n<<BigInt(i), all=bit(E.length)-1n;
 let covered=0n;
 const masks=parts.map(str=>{
   const A=str.split(" ").map(z=>[parseInt(z[0],16), parseInt(z[1],16)]);
   const reached=new Set(A[0]);
   for(let pass=0;pass<A.length;pass++)for(const [a,b] of A)if(reached.has(a)||reached.has(b))reached.add(a),reached.add(b);
   if(A.some(([a,b])=>!reached.has(a)||!reached.has(b)))throw Error("not connected");
   let mask=0n;
   for(const [a,b] of A){const h=bit(I[a][b]);if((covered|mask)&h)throw Error("duplicate");mask|=h;}
   covered|=mask;return mask;
 });
 if(covered!==all)throw Error("not a partition");
 const p3=[];
 for(let b=0;b<m;b++)for(let a=0;a<m;a++)for(let c=a+1;c<m;c++)if(a!==b&&c!==b)
    p3.push([I[a][b],I[b][c],bit(I[a][b])|bit(I[b][c]),bit(I[a][c]),(a<b)^(c<b)]);
 function consistent(g){
   const par=E.map((_,i)=>i), x=E.map(()=>0);
   function root(i){if(par[i]===i)return i;const j=par[i];par[i]=root(j);x[i]^=x[j];return par[i];}
   for(const [i,j,ends,chord,w] of p3)if((g&ends)===ends&&!(g&chord)){
     const a=root(i),b=root(j),v=w^x[i]^x[j];
     if(a===b){if(v)return false;}else{par[a]=b;x[a]=v;}
   }
   return true;
 }
 let unions=0;
 for(let i=1;i<2**(masks.length-1);i++){
   let g=0n;for(let j=0;j<masks.length;j++)if(i>>j&1)g|=masks[j];
   if(consistent(g)&&consistent(all^g))throw Error([m,i,"no obstruction"]);
   unions++;
 }
 console.log([m,E.length-masks.length,unions]);
}
```
