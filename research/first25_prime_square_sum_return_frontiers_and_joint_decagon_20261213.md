# Frozen first-25 prime ports: exact return frontiers and a joint decagon

Start from the atlas [frozen first exits](https://github.com/eliottcassidy2000/math/commit/75d27e7c1cb263075b5a9a81ebb856c9289bb436), [three-edge integer relay](https://github.com/eliottcassidy2000/math/commit/91f3822f0a3562f2aec359e05434d1bc6428d019), [odd-label parity rule](https://github.com/eliottcassidy2000/abstract-structures/commit/cf5b1677ff95fd4192cf4e6321e5384e2760e434), and [Euler’s prime four-edge witness](https://github.com/eliottcassidy2000/abstract-structures/commit/ea589ea711bdf7d7dd11eaf1bcec032922440e41). Freeze the first 25 primes through 97, and allow only primes above 97 as new vertices. An outside return between a,b must be induced and may have no unintended edges to the frozen bank. Measure both its length and its cap (largest new prime).

| Pair | First cap allowing any return | Length at that cap | Shortest possible length | Minimum cap at shortest length |
|---|---:|---:|---:|---:|
| 37,43 | 1259 | 3 | 3 | 1259 |
| 37,67 | 2543 | 7 | 3 | 2879 |
| 43,67 | 1319 | 6 | 4 | 7607 |

Thus the earliest possible connection can use *more* steps. The corresponding first-threshold paths are:
```
37–1259–857–43
37–2267–2357–2543–2081–419–257–67
43–281–1319–1181–419–257–67
```
At minimum length the last two instead have paths 37–2879–257–67 and 43–857–7607–1229–67. All seeds are isolated in the frozen bank. Below three steps no return exists: there is no direct edge, and the gaps 6 and 30 cannot split into two squares' difference (they are 2 mod 4). The gap 24 between 43 and 67 has even factor pairs (2,12),(4,6) yielding negative common labels −18 and −42. The 43,67 path must have even length because adjacent odd primes must differ in their residue class mod 4.

## One simultaneous shortest-return system

Choosing each individual minimum-cap path *does not* give independent routes: two use 857. The exact optimum for a simultaneous, internally disjoint, chordless system of shortest-length returns is nevertheless still **7607**. The single minimizing assignment of rooted paths is
```
37–6047–3557–43
37–2879–257–67
43–857–7607–1229–67
```
Their union is an induced 10-cycle and has no additional contact with the frozen bank. In cyclic order starting at 37 toward 6047, the ten edge square roots are (78,98,60,30,92,94,36,18,56,54). Its lower bound comes from the individual shortest 43,67 bound, so global gluing costs no extra height but changes which intermediate labels must be used.

## Exact replay

Primality is by trial division. For the first cap at *any* length, add every eligible prime in increasing order (discard it if it touches a frozen vertex other than the two designated endpoints). At the first connection, a shortest path in this graph is automatically induced and cannot have a chord to either endpoint. For fixed length three, enumerate both private endpoint menus. For length four enumerate those menus and the finite square-root list for the one middle prime, which cannot meet any frozen vertex. Test disjointness and the absence of cross-edges between the three sets of new vertices. Each threshold lower bound is a finite exhaustion below an explicit witness cap, not a claim about prime density.

```js
const F=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const sq=x=>Math.floor(Math.sqrt(x))**2===x;
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const roots=(a,N)=>Array.from({length:Math.floor(Math.sqrt(N+a))+1},(_,k)=>k*k-a).filter(x=>x>97&&prime(x));
const menu=(a,N)=>roots(a,N).filter(x=>F.every(b=>a===b||!sq(x+b)));
function first(a,b,N){
 const L=[a,b],A=[[],[]],r=[0,1];
 const root=i=>{while(i!==r[i])i=r[i];return i;};
 for(let p=101;p<=N;p+=2)if(prime(p)&&F.every(q=>q===a||q===b||!sq(q+p))){
  const i=L.length;L.push(p);A.push([]);r.push(i);
  for(let j=0;j<i;j++)if(sq(p+L[j])){A[i].push(j);A[j].push(i);r[root(j)]=root(i);}
  if(root(0)!==root(1))continue;
  const Q=[0],prev=new Map([[0,-1]]);
  for(let h=0;h<Q.length&&!prev.has(1);h++)for(const j of A[Q[h]])if(!prev.has(j)){prev.set(j,Q[h]);Q.push(j);}
  const out=[];for(let j=1;j>=0;j=prev.get(j))out.unshift(L[j]);
  return [p,out.length-1];
 }
}
const N=7607,[A,B,C]=[37,43,67].map(x=>menu(x,N));
const tri=(S,T)=>S.flatMap(x=>T.filter(y=>x!==y&&sq(x+y)).map(y=>[x,y]));
const P=tri(A,B),Q=tri(A,C),R=B.flatMap(x=>C.flatMap(y=>x!==y&&!sq(x+y)?roots(x,N).filter(z=>z!==x&&z!==y&&sq(z+y)&&F.every(a=>!sq(a+z))).map(z=>[x,z,y]):[]));
const best=S=>Math.min(...S.map(x=>Math.max(...x)));
if([P,Q,R].map(best).join()!=="1259,2879,7607")throw Error("shortest");
if([[37,43],[37,67],[43,67]].map(([a,b])=>first(a,b,N).join(":")).join()!=="1259:3,2543:7,1319:6")throw Error("first");
const dis=(A,B)=>A.every(a=>B.every(b=>a!==b&&!sq(a+b)));
const J=P.flatMap(p=>Q.filter(q=>dis(p,q)).flatMap(q=>R.filter(r=>dis([...p,...q],r)).map(r=>[...p,...q,...r])));
if(J.length!==1||J[0].join()!=="6047,3557,2879,257,857,7607,1229")throw Error("joint");
```
