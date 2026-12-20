# Paley histogram, every simple cycle count, and every path count can still collide

[Riemann's five-vertex witness](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md) shows that the entire unnamed Paley shift histogram may not determine the induced tournament. At p=31 the two centered supports
```
A = ±{2,3,4,9},    B = ±{3,4,6,7}
```
give a stronger failure. Use the arc x→y when y−x is a nonzero square. The following data agree **exactly**:

| Register | Common value |
|---|---|
| ambient histogram of outgoing hits | (0,0,5,7,10,5,4,0,0) |
| induced outdegree multiset | (2,3,3,3,4,4,4,5) |
| simple directed cycles, lengths 3 through 8 | (18,35,64,90,86,43) |
| directed simple paths, on 1 through 8 vertices | (8,28,92,250,544,900,1000,561) |

Thus even the Hamilton-path count agrees, along with every shorter simple path count and every simple cycle count. The *labeled by degree* arc still disagrees: in A the unique degree-2 vertex 29 points to the unique degree-5 vertex 2, whereas in B the degree-5 vertex 27 points to the degree-2 vertex 4. This certifies nonisomorphism without trying relabelings. Closed **walks** do distinguish them: at length seven the traces are 4648 and 4634, so the simple-cycle inventory should not be confused with the adjacency spectrum.

At p=19 there is also a shorter intermediate collision: ±{1,2,4} and ±{1,2,3} have the same full histogram (0,2,5,7,4,1,0) and both have seven directed 4-cycles, but have four and six directed 5-cycles. No claim is made that p=31 is the lowest field order for the stronger collision.

## A restriction on what this transfers to

These are reflection-symmetric ambient supports, not two specific prime-gap templates. In fact, within the **complete two-nonsquare family** S_c={x : χ(x)=χ(c−x)=−1} at any one prime p≡3 mod 4, cardinality already identifies the induced tournament up to isomorphism for nonempty c≠0. The character expansion gives |S_c|=(p−1+2χ(c))/4, separating the two square classes of c. If χ(c)=χ(c′), the map x↦(c′/c)x sends S_c to S_c′ and is a Paley automorphism because its multiplier is a square. This does not apply to truncated images or deletion of named offsets. So the general collision does not establish a collision between complete two-low ramp boards at a fixed prime.

## Exact replay

```js
function records(p,a){
 const Q=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
 const edge=(x,y)=>+Q.has((y-x+p)%p),n=a.length;
 const G=a.map(x=>a.map(y=>edge(x,y))),degree=G.map(r=>r.reduce((s,x)=>s+x,0));
 const h=Array(n+1).fill(0);
 for(let x=0;x<p;x++)h[a.reduce((s,y)=>s+edge(x,y),0)]++;
 const C=Array(n+1).fill(0),P=Array(n+1).fill(0);
 function walk(root,last,mask,k){
  P[k]++;
  if(k>=3&&G[last][root])C[k]++;
  for(let j=0;j<n;j++)if(!(mask>>j&1)&&G[last][j])walk(root,j,mask|1<<j,k+1);
 }
 for(let i=0;i<n;i++)walk(i,i,1<<i,1);
 const tr=[];let M=G;
 for(let k=1;k<=n;k++){
  tr.push(M.reduce((s,r,i)=>s+r[i],0));
  M=M.map(r=>a.map((_,j)=>r.reduce((s,x,i)=>s+x*G[i][j],0)));
 }
 const lo=degree.indexOf(Math.min(...degree)),hi=degree.indexOf(Math.max(...degree));
 return {h,degree:degree.slice().sort((x,y)=>x-y),C:C.slice(3).map((x,i)=>x/(i+3)),P:P.slice(1),tr,extremeArc:G[lo][hi]};
}
const S=(p,L)=>L.flatMap(d=>[d,p-d]);
const A=records(31,S(31,[2,3,4,9])),B=records(31,S(31,[3,4,6,7]));
for(const k of ["h","degree","C","P"])if(A[k].join()!==B[k].join())throw Error(k);
if(A.extremeArc!==1||B.extremeArc!==0||A.tr[6]!==4648||B.tr[6]!==4634)throw Error("separation");
const U=records(19,S(19,[1,2,4])),V=records(19,S(19,[1,2,3]));
if(U.h.join()!==V.h.join()||U.C[1]!==7||V.C[1]!==7||U.C[2]!==4||V.C[2]!==6)throw Error("intermediate");
```

[The anonymous-score decoder](https://github.com/eliottcassidy2000/math/blob/6711b9b5910862b6271eaef249301e1d35499909/research/erdos-paley-anonymous-histogram-recovers-tournament-scores.md) explains why the stars agree. [Named Paley inversion](https://github.com/eliottcassidy2000/math/blob/be1fad0f5dac29665038c30e1d34dc2c0d3e2089/research/riemann-gilbreath-paley-shift-count-inverts-marked-ramp-support.md) explains why the information loss is specifically the removal of shift names. The [opposite quadratic-image gate](https://github.com/eliottcassidy2000/abstract-structures/blob/4664c0551ee51a099d11c0992721901506a63b79/abstract-concepts/opposite-quadratic-images-vanishing-shift-gate.md) supplies the stricter family in which the numerical ambiguity disappears. This is finite tournament structure, not an elliptic rank test or a claim about consecutive primes.
