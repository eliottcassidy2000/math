# Shift 30: common-start frontier through prime 89

Extend [the cap-73 common-start result](https://github.com/eliottcassidy2000/math/blob/05f98d480f2c28cdb34375a9aa940a5d95e85e08/research/gilbreath-shift-thirty-common-start-cap73-pareto.md), keeping all twelve endpoints protected. Let x count unresolved odd sites on the eleven-endpoint window; let y count them on the full window. Counts are physical CRT starts, not merely distinct survivor sets.

| Last prime | Undominated (x,y) with physical start counts |
|---:|---|
| 73 | (45,54): 1; (46,53): 26; (47,51): 8 |
| 79 | (42,53): 1; (43,50): 7; (44,48): 6 |
| 83 | (39,50): 1; (40,48): 8; (41,46): 17; (42,45): 19 |
| 89 | (37,45): 1; (38,44): 34; (39,43): 33; (40,42): 7 |

The unique old-window champion changes when appending 79, including its already committed choice mod 5 (excluded half-offset 3 at 73, but 1 at 79). The champion at 83 *does* extend the one at 79. Optimizing the old window alone therefore can both strand a start and subsequently preserve it. Appending 89 reverses the old-window winner again, back to the half-offset residue 3 mod 5. The four cap-89 points all satisfy x+y=82: any positive linear reweighting with unequal coefficients selects an extreme and misses all 67 interior policies. By comparison the middle cap-73 point is strictly above the lower convex envelope and is missed even by allowing ties. The full-window-optimal start has two old-window sites of regret at cap 79, but three at cap 83. None of this says which starts have prime endpoints; the [short-stride twelve-endpoint hits](https://github.com/eliottcassidy2000/abstract-structures/blob/97694e1e601412cd68399ed263cb516c34098f7f/abstract-concepts/gilbreath-shift-thirty-first-prime-endpoint-tuples-and-interior-obstructions.md) are independent and had extra primes.

## Three independent optimistic bounds

For each unused prime, tally its best deletion in the old window, in the suffix, and in the full window. Add each kind separately across unused primes. Subtracting from the corresponding current count gives three lower bounds; in particular the new full count is at least the larger of the direct full bound and the sum of the old and suffix bounds. The bound is valid because disregarding the intersection of deletions can only overestimate how much can be removed. Prune only if an attained pair *strictly* dominates the bound pair; equality must be kept to recover physical counts. Seeds initialize upper witnesses but are counted only once found by the exhaustive traversal.

```js
function solve(Q,seeds){
 const E=[0,30,62,99,137,167,215,245,275,305,335,365];
 const I=Array.from({length:364},(_,i)=>i+1).filter(i=>!E.includes(i));
 const x0=I.filter(i=>i<335).length,N=Math.ceil(I.length/32);
 const mask=(n)=>Uint32Array.from({length:N},(_,i)=>
   2**Math.max(0,Math.min(32,n-32*i))-1);
 const first=mask(x0),root=mask(I.length);
 const opts=Q.map(p=>Array.from({length:p},(_,r)=>r)
  .filter(r=>E.every(h=>h%p!==r)).map(r=>{
   const m=new Uint32Array(N);
   I.forEach((h,i)=>{if(h%p===r)m[i>>>5]|=1<<(i&31)});
   return{r,m};
  }));
 function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
  return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}
 function count(a,b){let x=0,y=0;for(let j=0;j<N;j++){
  const z=a[j]&b[j];x+=pop(z&first[j]);y+=pop(z);}
  return [x,y,y-x];}
 let front=[];const R=[],scratch=opts.map(()=>new Uint32Array(N));
 const dominated=(x,y)=>front.some(z=>z.x<=x&&z.y<=y&&(z.x<x||z.y<y));
 function record(x,y,a,w){
  if(dominated(x,y))return;
  front=front.filter(z=>!(z.x>=x&&z.y>=y&&(z.x>x||z.y>y)));
  const old=front.find(z=>z.x===x&&z.y===y);
  if(old){old.w+=w;if(w)old.a=a.slice();}
  else front.push({x,y,w,a:a.slice()});
 }
 for(const s of seeds){
  const v=root.slice(),a=[];
  for(let i=0;i<Q.length;i++){
   const o=opts[i].find(z=>z.r===s[i])??
     opts[i].slice().sort((b,c)=>count(v,c.m)[1]-count(v,b.m)[1])[0];
   a.push(o.r);for(let j=0;j<N;j++)v[j]&=~o.m[j];
  }
  const [x,y]=count(v,root);record(x,y,a,0);
 }
 const rem=(x,y,old,full,suf)=>{
  const X=Math.max(0,x-old);
  return [X,Math.max(0,y-full,X+Math.max(0,y-x-suf))];
 };
 function go(i,v,x,y){
  if(i===Q.length){record(x,y,R,1);return;}
  const stats=opts[i].map(o=>count(v,o.m)), B=[0,0,0], A=[0,0,0];
  for(let k=i;k<Q.length;k++){
   const t=k===i?stats:opts[k].map(o=>count(v,o.m));
   for(let l=0;l<3;l++)(k===i?A:B)[l]+=Math.max(...t.map(z=>z[l]));
  }
  if(dominated(...rem(x,y,...A.map((z,j)=>z+B[j]))))return;
  for(let k=0;k<opts[i].length;k++){
   const [a,b]=stats[k],X=x-a,Y=y-b;
   if(dominated(...rem(X,Y,...B)))continue;
   const o=opts[i][k],q=scratch[i];R[i]=o.r;
   for(let j=0;j<N;j++)q[j]=v[j]&~o.m[j];go(i+1,q,X,Y);
  }
 }
 go(0,root,x0,I.length);return front.sort((a,b)=>a.x-b.x);
}
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89];
let seeds=[[1,1,3,4,12,4,18,14,9,23,33,27,7,8,29,20,43,2,39,44],
 [1,3,3,9,5,9,13,2,6,21,11,31,41,22,49,14,29,53,36,53]];
for(const cap of [73,79,83,89]){
 const a=solve(P.filter(p=>p<=cap),seeds);seeds=a.map(z=>z.a);
 console.log(cap,a.map(z=>[z.x,z.y,z.w]));
}
```
