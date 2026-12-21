# Hybrid physical/indexed reads repair one lie in the full cap-six phase

[Littlewood's finite twenty-tape experiment](https://github.com/eliottcassidy2000/math/blob/5174da49c12b84037b3c6b9da522f96512aa581b/research/littlewood-gilbreath-full-phase-physical-occupancy-read-budgets.md) cannot correct one wrong *physical occupancy bit* even with every physical site read. Here a question may instead ask for the offset of the j-th occupied **interior** site, or its absence. The endpoint offsets 0 and 78 are given, and the target is reject or accept with the mod-three label. Exactly one answer may be wrong, whether to a physical or indexed question. Neither question may be asked twice; a physical read and an indexed read are distinct operations.

* The unique optimal fixed bank has **13 reads**: physical offsets 6,10,18,22,36,40,42,46 and interior indices 1,2,3,5,6.
* The adaptive optimum is **8 reads**, and it needs at most **two indexed reads on any branch**. Imposing at most one indexed read on each branch makes correction impossible, even without any total-read cap.

These are worst-case budgets on the full twenty-tape family, not the six-corner indexed-only family. They do not rely on or assert consecutive-prime realization of every tape.

## Fixed: the distance-two obstructions force the extra reads

A fixed bank corrects one wrong report iff its cross-output Hamming distances are all at least three. Compute those distances on the full hybrid family first. If a cross-output pair differs on exactly three questions, every one of those three is mandatory. For example the pair 3245435436 / 3263435436 differs at physical offsets 18 and 22 and indexed interior position 3; it forces all three. Interior index 1 is independently forced by the pair 3623435436 / 5423435436, and index 2 by 3263435436 / 3623435436. The analogous one-swap pairs at physical offsets 36,40 and 42,46 force their indexed positions 5 and 6. Together these certificates force exactly the 13 listed reads. Checking all cross-output pairs on this union shows distance at least three, so the same union is sufficient and uniquely smallest.

## Adaptive: spend the stronger reads only on lanes that need them

Use masks A and B for candidates that have used zero and one lie respectively. A question with truthful-answer mask S sends (A,B) to (A∩S,(B∩S)∪(A\S)); a wrong answer outside the indexed answer alphabet is represented by S=∅. Physical answers are binary. An indexed tag consumes one of the remaining indexed credits regardless of whether it is truthful. Questions constant on A∪B can be dropped: on the truthful branch they use time without resolving any uncertainty. In a lower-bound check, a pair of candidates of different output with remaining lie budgets a,b needs at least 1+a+b unasked separating coordinates. Otherwise an adversary can answer consistently for both, allocating the differing reports against their two budgets. The remaining total reads and indexed credit give an additional upper bound on how many such differences can ever be used.

The exact replay below exhausts the remaining question choices in this state recursion. With sixteen nonconstant questions available, indexed budget one is impossible even at depth sixteen. Depth seven is impossible even with unrestricted indexed use; depth eight with indexed budget two succeeds. Those checks give both independent sharp bounds.

```js
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78], A=[];
for(let m=0;m<1<<14;m++){
 const t=W.filter((_,j)=>j===0||j===15||(m>>(j-1)&1));
 const g=t.slice(1).map((x,j)=>(x-t[j])/2);
 if(g.length<5||g.some(x=>x>6)||g.slice(4).some((x,j)=>(x+g[j])%2===0))continue;
 let r=g;
 for(let k=0;k<4;k++)r=r.slice(1).map((x,j)=>Math.abs(x-r[j]));
 A.push({m,t:t.slice(1,-1),z:r.every(x=>x===1)?(g[2]-g[5]+30)%3:-1});
}
const n=A.length, all=(1<<n)-1, N=Array.from({length:n},(_,i)=>i), Q=[];
for(let j=0;j<24;j++){
 const m=new Map;
 for(let i of N){const v=j<14?(A[i].m>>j&1):(A[i].t[j-14]??-1);m.set(v,(m.get(v)??0)|1<<i)}
 if(m.size>1)Q.push({j,b:[...m.values(),...(j>=14?[0]:[])]})
}
const U=(1<<Q.length)-1,P=Q.reduce((s,q,i)=>q.j<14?s|1<<i:s,0),I=U^P;
const pc=x=>{let y=0;for(;x;x&=x-1)y++;return y};
const output=[-1,0,1,2].map(z=>N.reduce((s,i)=>A[i].z===z?s|1<<i:s,0));
const D=N.map(i=>N.map(j=>Q.reduce((s,q,k)=>q.b.some(b=>!!(b&(1<<i))!==!!(b&(1<<j)))?s|1<<k:s,0)));
let mandatory=0;
for(let i of N)for(let j=i+1;j<n;j++)if(A[i].z!==A[j].z&&pc(D[i][j])===3)mandatory|=D[i][j];
if(pc(mandatory&P)!==8||pc(mandatory&I)!==5||N.some(i=>N.some(j=>A[i].z!==A[j].z&&pc(D[i][j]&mandatory)<3)))throw Error("fixed");
function feasible(depth,budget){
 const memo=new Map();
 function f(a,b,rem,d,j){
  const u=a|b;
  if(output.some(s=>!(u&~s)))return true;
  if(d<=0)return false;
  if(!j)rem&=P;
  const key=[a,b,rem,d,j].join();
  if(memo.has(key))return memo.get(key);
  for(let x=u;x;){const xi=x&-x,i=31-Math.clz32(xi);x^=xi;
   for(let y=x;y;){const yi=y&-y,k=31-Math.clz32(yi);y^=yi;
    if(A[i].z===A[k].z)continue;
    const m=D[i][k]&rem, req=1+Number(!!(a&xi))+Number(!!(a&yi));
    if(Math.min(d,pc(m&P)+Math.min(j,pc(m&I)))<req){memo.set(key,false);return false}
   }
  }
  for(let z=rem;z;z&=z-1){
   const bit=z&-z,k=31-Math.clz32(bit),q=Q[k];
   if(q.b.some(s=>(s&u)===u))continue;
   let ok=true;
   for(const s of q.b){
    const aa=a&s,bb=(b&s)|(a&~s);
    if((aa|bb)&&!f(aa,bb,rem^bit,d-1,j-Number(q.j>=14))){ok=false;break}
   }
   if(ok){memo.set(key,true);return true}
  }
  memo.set(key,false);return false
 }
 return f(all,0,U,depth,budget);
}
const checks=[feasible(Q.length,1),feasible(7,7),feasible(8,2)];
if(String(checks)!=="false,false,true")throw Error("adaptive "+checks);
```
