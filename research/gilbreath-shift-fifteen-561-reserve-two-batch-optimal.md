# Two batches attain the adaptive optimum for both 561-prime reserves

At four real losses and two false flags the [joint frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) has exactly two 561-prime profiles. **Both attain their unrestricted adaptive depth in two batches.** The better profile uses 3 queries in parallel and at most 6 after their replies, instead of the best fixed 11. The other needs 3+7 instead of the best fixed 12.

Every optimal two-batch opening includes the same three distinct physical reads: the site-70 reserves for the nine-read profile and the site-64 reserves for the ten-read profile, using the original half-offset indexing. There are respectively 12 and 18 grouped optimal openings, each with a unique shortest one of size three.

For the nine-read strategy start with the site-70 triple. If all three are reported lost, stop. If none is reported lost, use multiplicities (0,0,3,0,1,1,1) in the replay's second profile column order. If one or two is reported lost, use (0,0,2,2,1,0,1). After the final batch choose a class outside the union of killed classes across compatible dangerous worlds.

The replay starts with the pinned frontier's dangerous worlds and associated class masks. Other worlds cannot kill any class. A batch of t queries with matching truth columns contributes h lies when its truth bit is zero and t−h when it is one, where h is the number of reported losses. Thus enumerating count vectors by type preserves all transcripts and the no-reread rule. A state with no four-class union can stop, since later replies only remove worlds. The calculation certifies the two-batch policies and opening census; the unrestricted lower bounds and storage classification are those of the pinned frontier. This does not establish endpoint primality.

```js
function rounds(row){
 const {worlds,fail,groups}=row;
 const A=groups.map(g=>g.length);
 const M=groups.map(([q])=>worlds.map(x=>Number(x.includes(q))));
 const dead=D=>D.reduce((m,z,i)=>m|(z<=2?fail[i]:0),0)===15;
 const comb=(V,d,fn,i=0,C=[])=>{
  if(i===V.length)return d===0&&fn(C);
  const max=Math.min(d,V[i]),min=Math.max(0,d-V.slice(i+1).reduce((a,b)=>a+b,0));
  for(let j=min;j<=max;j++){C.push(j);const q=comb(V,d-j,fn,i+1,C);C.pop();if(q)return q;}
  return false;
 };
 const move=(D,B)=>{
  const next=new Set,add=(i,V)=>{
   if(!dead(V))return;
   if(i===B.length){next.add(V.join(''));return;}
   for(let h=0;h<=B[i];h++)add(i+1,V.map((z,j)=>Math.min(3,z+(M[i][j]?B[i]-h:h))));
  };
  add(0,D);
  return [...next].map(s=>Array.from(s,Number));
 };
 const memo=new Map();
 function test(D,V,d,r){
  if(!dead(D))return [];
  if(!r||!d)return null;
  const key=D.join('')+'/'+V.join('')+'/'+d+'/'+r;
  if(memo.has(key))return memo.get(key);
  for(let b=r===1?d:1;b<=d;b++){
   const v=comb(V,b,B=>{
    const O=move(D,B),W=V.map((z,i)=>z-B[i]);
    if(O.every(Q=>test(Q,W,d-b,r-1)!==null))return B.slice();
    return false;
   });
   if(v){memo.set(key,v);return v;}
  }
  memo.set(key,null);return null;
 }
 let table=[];
 for(let r=1;r<=7;r++){
  let d=row.depth;while(d<=row.fi&&!test(worlds.map(()=>0),A,d,r))d++;
  table.push([r,d,test(worlds.map(()=>0),A,d,r),memo.size]);
  if(d===row.depth)break;
 }
 const openings=[];for(let b=1;b<=row.depth;b++)comb(A,b,B=>{const V=A.map((z,i)=>z-B[i]),O=move(worlds.map(()=>0),B);const K=O.map(D=>[D,test(D,V,row.depth-b,1)]);if(K.every(x=>x[1]!==null))openings.push({B:B.slice(),K});return false;});return {table,openings};
}
const rows=[{"depth":10,"fi":12,"groups":[[5,17,10900,10901],[11,31,10000],[10500,10501,10502],[10400,10401,10402],[41,10200,10201],[3]],"worlds":[[3,11,31,10000],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[7,3,5,14,12]},{"depth":9,"fi":11,"groups":[[10500,10501,10502],[17,10900,10901],[10400,10401,10402],[41,10200,10201],[11,10300],[3],[5]],"worlds":[[3,5,11,10300],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[13,3,5,14,12]}];
const z=rows.map(rounds);
if(z.map(x=>x.table.map(a=>a[1]).join()).join(';')!=='12,10;11,9')throw Error('depths');
if(z.map(x=>x.openings.length).join()!=='18,12')throw Error('opening count');
for(let i=0;i<2;i++){
 const j=[3,0][i], a=z[i].openings;
 if(a.some(x=>x.B[j]!==3)||a.filter(x=>x.B.reduce((s,y)=>s+y,0)===3).length!==1)throw Error('forced triple');
}

```
