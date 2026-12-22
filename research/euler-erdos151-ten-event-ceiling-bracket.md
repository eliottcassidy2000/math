# Ten triangle-free events: bracket 12–14, exact on the 5-by-5 bank

Start from [Hadamard's independent-neighborhood insertion bound](https://github.com/eliottcassidy2000/math/commit/b99455abd62137cae9e1d2cc77129c4007affc3c) and the [triangle-free cone dictionary](https://github.com/eliottcassidy2000/math/commit/2acea9bffc2ed2f0ad8323703374249dc9e2a495). On ten spoke events the maximum unweighted legal excess lies between 12 and 14. A sector with at most 21 precedence edges cannot exceed 12. A full K5,5 sector has sharp excess exactly 12; hence any counterexample to 12 must have 22–25 arcs but not be a full K5,5.

Proof. Pad with isolates to ten events. The affine lower bound d²(1/2−ρ_d)≥49d/30−16/5 still holds at new degree d=9, where ρ_9=187/560. Therefore feedback arcs ≤(13/75)E+16/5. Mantel gives E≤25 and the upper bound 113/15<8; E≤21 gives <7. These bounds are integral, and legal excess doubles feedback count.

For K5,5 enumerate the unordered multisets of five binary column masks of length five. There are binom(36,5)=376992 of them. For every row order the cheapest column cut costs its population minus the maximum prefix height of the signed word. Summing and minimizing over 120 row orders gives exact worst cost 6, attained by 104 distinct column multisets. In particular [10,20,5,10,17] attains 6. The orientation dictionary realizes it with all ten events switching in the same sector and base edges unchanged. A nonbipartite dense case, or a smaller bipartition not covered by completing to K5,5, is not automatically excluded.

```js
const P=[];
function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}
perm([],[0,1,2,3,4]);
const D=Array.from({length:32},(_,x)=>P.map(o=>{
 let w=x.toString(2).split("1").length-1,s=0,m=0;
 for(let j of o){s+=(x>>j&1)?1:-1;m=Math.max(m,s)}return w-m;
}));
let n=0,ties=0;
for(let a=0;a<32;a++)for(let b=a;b<32;b++)for(let c=b;c<32;c++)
 for(let d=c;d<32;d++)for(let e=d;e<32;e++){
  let v=Infinity;
  for(let j=0;j<120;j++){
   v=Math.min(v,D[a][j]+D[b][j]+D[c][j]+D[d][j]+D[e][j]);
   if(v<6)break;
  }
  if(v>6)throw Error("tariff");
  if(v===6)ties++;
  n++;
 }
if(n!==376992||ties!==104||
 Math.min(...P.map((_,i)=>[10,20,5,10,17].reduce((s,x)=>s+D[x][i],0)))!==6)
 throw Error("count");
```

Archive: [column multiset census](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), [named Hamilton inverse](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810), and [one-odd-cycle physical test](https://github.com/eliottcassidy2000/math/commit/b0c7b040903772352cb1ac65f6831f0a0d4fb994). This is a local reconfiguration result, not a resolution of Erdős #151.
