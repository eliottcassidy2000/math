# Equal Paley histograms, degree mixing, and Hamilton counts do not determine four-cycles

[Erdős's anonymous histogram theorem](https://github.com/eliottcassidy2000/math/blob/6711b9b5910862b6271eaef249301e1d35499909/research/erdos-paley-anonymous-histogram-recovers-tournament-scores.md) recovers the induced score multiset for symmetric supports. [Riemann's five-vertex collision](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md) shows that it can lose an edge between uniquely scored vertices. Here the collision survives a stronger read: the **whole directed degree-by-degree edge table**, as well as the Hamilton-path count.

Over F₁₁ direct x→y when y−x is a nonsquare. Let A=±{1,2,4} and B=±{1,2,3}. Both supports have anonymous hit histogram
```
(0,1,3,5,2,0,0)
```
and outdegree multiset (1,2,2,3,3,4). Their directed edge counts, row threshold giving the tail outdegree and column the head outdegree, are both
```
       1  2  3  4
   1   0  1  0  0
   2   1  1  2  0
   3   2  2  1  1
   4   1  2  1  0
```
Each has 29 directed Hamilton paths. Yet A has **7 directed four-cycles**, B has **6**. Their counts of directed cycles of lengths 3,4,5,6 are (6,7,4,3) and (6,6,6,2), respectively. The missing information lies in how multiple arcs are aligned, not in the single-edge degree-type frequencies.

## Small-prime boundary and replay

Enumerating all centered supports at primes 3,7,11, and testing orientation-preserving isomorphism within each histogram bucket, gives no nonisomorphic pair at 3 or 7. At 11 there are exactly 25 unordered pairs of size five and 25 of size six, and no others. The enumeration counts distinct labeled centered supports (not isomorphism classes). Both 11-buckets consist of ten supports. Thus 11 is the first prime in this Paley convention with a collision of induced tournament type; here the size-six example does not include the reflection center.

```javascript
function run(p){
 const h=(p-1)/2,N=1<<h,R=new Set(Array.from({length:p},(_,i)=>(i*i)%p));
 const edge=(a,b)=>!R.has((b-a+p)%p);
 function data(A){const D=A.map(i=>A.filter(j=>edge(i,j)).length),H=Array(A.length+1).fill(0);
  for(let i=0;i<p;i++)H[A.filter(j=>edge(i,j)).length]++;
  const E=[];for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(edge(A[i],A[j]))E.push(D[i]+":"+D[j]);
  return {A,D,H,E:E.sort().join()};
 }
 function iso(x,y){
  if(x.E!==y.E)return false;
  const A=x.A,B=y.A,n=A.length,cand=A.map((_,i)=>B.map((_,j)=>j).filter(j=>x.D[i]===y.D[j]));
  const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>cand[i].length-cand[j].length||i-j);
  const home=Array(n).fill(-1),used=Array(n).fill(false);
  function go(t){if(t===n)return true;const i=order[t];
   for(const j of cand[i])if(!used[j]&&order.slice(0,t).every(k=>edge(A[i],A[k])===edge(B[j],B[home[k]]))){home[i]=j;used[j]=true;if(go(t+1))return true;used[j]=false;home[i]=-1;}
   return false;
  }return go(0);
 }
 const map=new Map(),out={},counts={};
 for(let m=0;m<N;m++)for(let z=0;z<2;z++){
  const A=z?[0]:[];for(let j=1;j<=h;j++)if(m>>(j-1)&1)A.push(j,p-j);
  const d=data(A),key=d.H.join(),L=map.get(key)??[];
  for(const v of L)if(!iso(d,v)){counts[A.length]=(counts[A.length]??0)+1;if(!out[A.length])out[A.length]=[d,v];}
  L.push(d);map.set(key,L);
 }
 return {p,counts,out};
}
for(const p of [3,7])if(Object.keys(run(p).counts).length)throw Error("smaller collision");
const r=run(11);
if(JSON.stringify(r.counts)!=='{"5":25,"6":25}')throw Error("collision census");
const S=new Set([0,1,3,4,5,9]),edge=(x,y)=>!S.has((y-x+11)%11);
function read(A){
 const N=Array.from({length:11},(_,x)=>A.filter(y=>edge(x,y)).length),H=Array(7).fill(0);
 for(const a of N)H[a]++;
 const d=A.map(x=>A.filter(y=>edge(x,y)).length),E=Array(16).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(edge(A[i],A[j]))E[4*(d[i]-1)+d[j]-1]++;
 let paths=0;const cyc=Array(7).fill(0);
 function path(t,i){if(t===63){paths++;return;}for(let j=0;j<6;j++)if(!(t>>j&1)&&edge(A[i],A[j]))path(t|1<<j,j);}
 function loop(t,i,f,k){
   if(k>=3&&edge(A[i],A[f]))cyc[k]++;
   for(let j=f+1;j<6;j++)if(!(t>>j&1)&&edge(A[i],A[j]))loop(t|1<<j,j,f,k+1);
 }
 for(let f=0;f<6;f++){path(1<<f,f);loop(1<<f,f,f,1);}
 return [H.join(),E.join(),paths,cyc.slice(3).join()];
}
const X=read([1,10,2,9,4,7]),Y=read([1,10,2,9,3,8]);
if(X[0]!=="0,1,3,5,2,0,0"||X[0]!==Y[0]||X[1]!==Y[1]||X[2]!==29||Y[2]!==29||X[3]!=="6,7,4,3"||Y[3]!=="6,6,6,2")throw Error("readout");
```

This separates anonymity, internal scores, degree mixing, and nonlocal directed motifs. It is a local tournament obstruction; it does not limit named shift reads, infer elliptic rational rank, or give prime adjacency.
