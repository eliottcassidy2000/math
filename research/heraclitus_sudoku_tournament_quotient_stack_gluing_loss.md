# Merging actual tournament classes destroys almost all of the Sudoku compatibility read

The [marked 8×8 comparison](https://github.com/eliottcassidy2000/math/blob/188dcd02a9b3572780c4a4ba3e7020202d84cc2d/research/heraclitus_sudoku_64_tiling_cube_eight_by_eight_smith_gluing.md) gives 343 compatible ordered pairs of 64 columns: in every two-bit group both labels are zero or both nonzero and distinct, and the third label is forced. Suppose we retain only the two **unmarked tournament isomorphism classes**, not the two tilt labels. What is the best possible deterministic compatibility classifier? A classifier can assign yes or no separately to each ordered pair of class labels, including agreeing class labels. This is not the symbolic 20-valued quotient used for other repair results.

| observation on the two tilings | minimum wrong answers among all 4096 ordered pairs | number of gauges attaining it | minimum with transitive zero | opposite-edge pairs with transitive zero |
|---|---:|---:|---:|---:|
| actual tournament isomorphism (12 classes) | 337 | 25 | 340 | 340 |
| actual tournament isomorphism plus converse (10 classes) | 339 | 24 | 342 | 342 |

Every ordering starts with just 343 compatible pairs, so a classifier that always rejects already misses 343. Even the best possible registration and class-based predictor improves that by only six without converse, and only four when converse is merged. The minimum number of class-pair fibers containing *both* kinds of input is 58 and 49 respectively (those optima need not occur in the best error gauges). For the one-column target "how many of its three residues are defective?", the best ordinary-class decoder also misses at least 15 of 64 tilings. This is a finite quotient obstruction, not a conjecture about all tournament encodings or about every machine-readable Sudoku feature.

**Coverage and optimality.** A marked-cube isometry is an origin xor a coordinate permutation. The stack predicate is invariant under permuting the three bit pairs and swapping the two positions within each pair. Thus it suffices to test 15 perfect pairings of the six bits and 64 origins. For a pair of literal class fibers of sizes a,b, of which c marked ordered pairs are compatible, the exact error of the best answer is min(c, ab−c). Sum this over all fibers. The one-column target uses the same majority count with four possible defect totals.

Independent JS replay, exact integer counts:
```js
const P=X=>!X.length?[[]]:X.flatMap(x=>P(X.filter(y=>y!==x)).map(Y=>[x,...Y]));
const ps=P([0,1,2,3,4]), E=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const F=E.filter(([i,j])=>j!==i+1);
const L=Array.from({length:64},(_,x)=>{
 const A=Array.from({length:5},()=>Array(5));
 for(const [i,j] of E){const k=F.findIndex(([a,b])=>a===i&&b===j);A[i][j]=+(k<0||!(x>>k&1));A[j][i]=1-A[i][j];}
 const m=ps.map(p=>E.reduce((v,[i,j],k)=>v+(A[p[i]][p[j]]<<k),0)), a=Math.min(...m);
 return [a,Math.min(a,1023-Math.max(...m))];
});
function pair(A){if(!A.length)return [[]];return A.slice(1).flatMap(j=>pair(A.filter(x=>x!==A[0]&&x!==j)).map(p=>[[A[0],j],...p]));}
const out=[];
for(let c=0;c<2;c++){
 const Q=[...new Set(L.map(x=>x[c]))],q=Q.length,I=L.map(x=>Q.indexOf(x[c])),N=Q.map((_,i)=>I.filter(z=>i===z).length);
 let best=Infinity,nBest=0,minMixed=Infinity,minBase=Infinity,physical=-1,one=Infinity;
 for(const p of pair([0,1,2,3,4,5])){
  const T=Array.from({length:64},(_,x)=>p.map(([a,b])=>(x>>a&1)+2*(x>>b&1))), B=[];
  for(let x=0;x<64;x++)for(let y=0;y<64;y++)if(T[x].every((a,i)=>(!a&&!T[y][i])||a&&T[y][i]&&a!==T[y][i]))B.push([x,y]);
  if(B.length!==343)throw Error("predicate size");
  for(let o=0;o<64;o++){
   const v=Array(q*q).fill(0), h=Array.from({length:q},()=>[0,0,0,0]);
   for(const [x,y] of B)v[I[x^o]*q+I[y^o]]++;
   for(let x=0;x<64;x++)h[I[x]][T[x^o].filter(Boolean).length]++;
   let e=0,mix=0;
   v.forEach((w,i)=>{const t=N[i/q|0]*N[i%q];e+=Math.min(w,t-w);mix+=+(w>0&&w<t);});
   one=Math.min(one,h.reduce((sum,row,i)=>sum+N[i]-Math.max(...row),0));
   if(e<best){best=e;nBest=1;}else if(e===best)nBest++;
   minMixed=Math.min(minMixed,mix);
   if(!o)minBase=Math.min(minBase,e);
   if(!o&&JSON.stringify(p)==='[[0,5],[1,4],[2,3]]')physical=e;
  }
 }
 out.push([q,best,nBest,minMixed,minBase,physical,one]);
}
if(String(out[0])!=="12,337,25,58,340,340,15"||out[1].slice(0,6).join()!=="10,339,24,49,342,342")throw Error("quotient");
```
