# Four marked histories preserve a simultaneous lift of the five-way fiber

The [bare five-way primitive](https://github.com/eliottcassidy2000/math/blob/0f4040eb0380580c7c8065821f054d59b2b7bd9f/research/euler-wheel1155-five-way-shared-wheel-vs-adjacency.md) has a common finite-wheel lift. The [3124 history](https://github.com/eliottcassidy2000/math/blob/41798a36bd115d63ba108decfa078bf44ab8dafa/research/hadamard-gilbreath-wheel1155-five-way-common-prime-history.md) supplies a valid individual prime-tuple lift for each member, but the union of the five full histories fills every residue mod 13 and mod 17. In that history at most four can survive simultaneously on all finite wheels: the four product branches do, but adding the bypass to any product branch saturates at least one of those primes.

There are precisely **four** legal four-gap histories leading into the seven marked start states of the primitive whose union preserves the common lift:
```
starting residue mod 1155   fixed gaps   fourth-row observation of the five branches
1046                        1324         0010000122101
1042                        3324         0010000122101
1042                        2424         1110000122101
1042                        2154         3200000122101
```
In particular 2154 preserves the very same chosen observation 3200000122101 of the originally displayed primitive. There are ten legal four-gap histories entering the seven eligible states. This is a classification of their common divisibility lifts, not a simultaneous realization as consecutive prime blocks at a single prime, which remains impossible for distinct branches.

## Exact replay

```js
const Q=1155,ok=x=>x%3&&x%5&&x%7&&x%11;
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const states=new Set(["4,1,3,0","4,1,1,0","4,2,0,0","4,1,0,0","4,2,1,0","4,2,1,2","4,2,1,1"]);
const P=[2,3,5,7,11,13,17,19,23],out=[];
function step(d,x){let a=[x];for(let y of d)a.push(x=Math.abs(x-y));return a;}
function go(p,a){
 if(a.length<4){for(let x=1;x<=5;x++)if(ok(p-2*x))go(p-2*x,[x,...a]);return;}
 let E=[];for(let x of a)E=step(E,x);
 if(!states.has(E.join()))return;
 const L=new Set(),X=[];
 for(let w of W){
  let A=[0],D=E.slice(),v=[];
  for(let g of [...a,...w].map(Number)){A.push(A.at(-1)+2*g);if(!ok(p+A.at(-1)))throw Error("wheel");}
  for(let g of [...w].map(Number)){const e=step(D,g);v.push(e.pop());D=e;}
  if(D.join()!=="2,1,0,0")throw Error("end");
  L.add(v.join(""));X.push(A);
 }
 if(L.size!==1)throw Error("row");
 let pass=[];
 for(let m=1;m<32;m++){
  const U=[...new Set(X.flatMap((x,i)=>m>>i&1?x:[]))];
  if(P.every(q=>new Set(U.map(s=>s%q)).size!==q))pass.push(m);
 }
 out.push([p,a.join(""),[...L][0],pass]);
}
go(1066,[]);
if(out.length!==10)throw Error("history census");
const all=out.filter(a=>a[3].includes(31)).map(a=>a.slice(0,3).join()).sort();
if(all.join(";")!=="1042,2154,3200000122101;1042,2424,1110000122101;1042,3324,0010000122101;1046,1324,0010000122101")throw Error("all five");
const b=out.find(a=>a[1]==="3124")[3];
if(!b.includes(27)||b.some(m=>(m&4)&&m!==4))throw Error("bypass");
```
There are at most 23 sites in any union, so tests above 23 are automatic. For each prime outside the base wheel choose a missing residue and use CRT with the displayed starting class. This retains the same history and all five future words in a single finite-wheel phase.
