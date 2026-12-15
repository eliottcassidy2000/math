# The sharp-width span law starts at scale 16,017

The [two-template scale law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) is exact at every positive scale except the following **50**:
```
1, 5, 7, 9, 11, 13, 14, 18, 19, 21, 25, 33, 45, 55, 65, 77, 91, 99, 112, 117, 121, 143, 154, 182, 198, 209, 231, 234, 247, 273, 275, 325, 429, 495, 585, 715, 847, 1001, 1232, 1287, 1456, 1573, 2002, 2574, 2717, 3003, 3575, 6435, 11011, 16016
```
There are no ties between the designated template and another template at any scale where it wins. At the last exception s=16,016, word 812 wins with span 1,295,294; word 87 would give 1,305,304. Hence 16,017 is the least uniform onset. The statement is about admissible offsets at torsion width thirteen, not actual prime occurrence.

The finite certificate needs no full search for offsets at every scale. Compute the candidate span from the designated template. A competitor with translated half-gap sum T can only match or beat it if its minimum half-gap is at most floor((half the candidate span − sT)/13). If this cap is below one, discard it before any wheel work. Otherwise use its five local residue masks and test only positive half-gaps up to the cap. Beyond scale 195,182 the argument in the preceding note already gives strict separation: the one-unit T gap costs s, while even the largest possible half-gap saving is 13(15015−1).

Exact replay (JavaScript):
```js
const P=[3,5,7,11,13], I=[0,1,2,3,4,5,5,4,3,2,1,0], Z=[];
for(let w=0;w<1024;w++){
 let z=[0],i=0;
 for(const t of I)z.push(z.at(-1)+(t?((w>>i++&1)?t:-t):0));
 const mn=Math.min(...z);z=z.map(x=>x-mn);
 const T=z.reduce((a,b)=>a+b,0);
 const A=P.map(p=>Array.from({length:p},(_,m)=>m).filter(m=>{
  let x=0,u=1;for(const y of z){x=(x+2*(m+y))%p;u|=1<<x;}
  return u!==(1<<p)-1;
 }));
 Z.push({w,T,A});
}
const M=15015;
function first(w,s,lim=M){
 const A=Z[w].A.map((a,i)=>{const p=P[i];return s%p===0?1:a.reduce((m,x)=>m|(1<<((x*s)%p)),0)});
 if(A.some(x=>!x))return Infinity;
 for(let m=1;m<=Math.min(M,lim);m++)if(P.every((p,i)=>A[i]>>(m%p)&1))return m;
 return Infinity;
}
const exc=[],ties=[];
for(let s=1;s<=13*(M-1);s++){
 const base=s%3?87:155;
 const target=s*Z[base].T+13*first(base,s);
 let best=target, win=[base];
 for(const {w,T} of Z)if(w!==base){
  const lim=Math.floor((best-s*T)/13);if(lim<1)continue;
  const v=s*T+13*first(w,s,lim);
  if(v<best){best=v;win=[w];}
  else if(v===best)win.push(w);
 }
 if(best<target)exc.push([s,2*best,win,2*target]);
 else if(win.length>1)ties.push([s,win]);
}
if(exc.length!==50||ties.length||String(exc.at(-1))!=="16016,1295294,812,1305304")throw Error("census");
console.log(exc);
```
In spectral and height problems it is easy to bound a cutoff using the worst possible saving and never identify the actual last failed scale. Here the price comparison is in the same marked chamber, which makes the finite part exact.
