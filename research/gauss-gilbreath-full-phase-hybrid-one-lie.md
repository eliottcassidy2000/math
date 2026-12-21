# Mixing physical occupancy and indexed half-gaps repairs one lie

In the [twenty-tape phase](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md), [Littlewood's physical-offset read bank](https://github.com/eliottcassidy2000/math/blob/5174da49c12b84037b3c6b9da522f96512aa581b/research/littlewood-gilbreath-full-phase-physical-occupancy-read-budgets.md) cannot correct one wrong bit, no matter how many sites it reads. Treat each distinct report as independently faultable, allow one wrong answer in the entire session, and disallow rereads. Keep the same output: reject, or accept and give g_3−g_6 mod 3. The exact budgets with mixed report types are:

| Reports available | Fixed | Adaptive |
| --- | ---: | ---: |
| Physical occupancy + indexed half-gaps | 11 | 7 |
| Physical occupancy + indexed prime offsets | 13 | not needed here |
| All three types | 11 | 7 |

Even with all occupancy sites available, at least **three** indexed reports are necessary in any fixed bank, even if indexed offsets and gaps can be mixed. One optimal bank uses occupancy at 6,10,18,22,36,40,42,46 and half-gaps 1,3,6. Both adaptive optima can start by asking whether +36 is occupied. Indexed reports are distinct logical channels in this experiment, not computations from a single possibly corrupt stored site value. A coherent fault at one shared physical endpoint is a different model.

## Proof and replay

For a fixed bank every cross-output pair must differ on at least three queried reports. Branch on a pair below distance three and add the missing number of reports from its difference set; every feasible bank contains one of the extensions. Superset difference constraints may be discarded. The program below also prunes fixed banks with more than two indexed reports, proving that class impossible.

For feedback, keep two bitsets a,b of still possible tapes with exactly zero or one mismatch. A report whose value has fiber F sends the state to (a∩F,(a\F)∪(b∩F)); a response outside all live fibers sends it to (∅,a). Opposite outputs with respective remaining lie budgets u,v must differ on more than u+v unread reports, and eventual separation needs at least u+v+1 steps even with adaptive choice. To see this, answer jointly on coincident reports and spend one mismatch of either tape on a differing report until u+v are spent, so fewer steps cannot separate them. Distinct queries inducing the same live partition are interchangeable: their partitions remain equal after restriction, and interchanging answer names preserves the mismatch game. A constant query cannot improve the worst case. Recursing over the remaining genuinely different reports proves the six-read impossibility and constructs seven-read decision trees; it does not assume that the underlying tape is prime-realized.

```js
const text=console.log;
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78], A=[];
for(let m=0;m<1<<14;m++){
 let t=W.filter((_,j)=>j===0||j===15||((m>>(j-1))&1));
 let g=t.slice(1).map((x,i)=>(x-t[i])/2);
 if(g.length<5||g.some(x=>x>6)||g.slice(4).some((x,i)=>(x+g[i])%2===0))continue;
 let d=g;for(let k=0;k<4;k++)d=d.slice(1).map((v,j)=>Math.abs(v-d[j]));
 A.push({t,g,y:d.every(v=>v===1)?(g[2]-g[5]+300)%3:-1});
}
const O=W.map(w=>[w,...A.map(a=>+a.t.includes(w))]).filter(v=>new Set(v.slice(1)).size>1);
const P=Array.from({length:11},(_,i)=>[i+1,...A.map(a=>a.t[i])]).filter(v=>new Set(v.slice(1)).size>1);
const G=Array.from({length:10},(_,i)=>[i+1,...A.map(a=>a.g[i])]).filter(v=>new Set(v.slice(1)).size>1);
const hy={A,O,P,G};
function solve(hy, lists, limitExtra=Infinity){
const {A,O,P,G}=hy,Q=lists.flat(),total=Q.length,base=O.length, pc=m=>{let s=0;while(m){m&=m-1;s++}return s},diff=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i].y!==A[j].y){let m=0;for(let q=0;q<Q.length;q++)if(Q[q][i+1]!==Q[q][j+1])m|=1<<q;diff.push(m)}
const D=[...new Set(diff)].sort((a,b)=>pc(a)-pc(b)).filter((m,i,L)=>!L.slice(0,i).some(o=>(m&o)===o));
if(D.some(m=>pc(m)<3))return null;
const C=(1<<base)-1;let best=total+1,out=[],seen=new Set(),nodes=0;
function go(B,k){
 if(k>best||pc(B&~C)>limitExtra||seen.has(B))return;seen.add(B);nodes++;
 let choices=null, need=0,bound=Infinity;
 for(const d of D){const have=pc(d&B);if(have>=3)continue;const x=d&~B,n=pc(x),h=3-have;if(k+h>best)return;
 const cost=h===1?n:h===2?n*(n-1)/2:n*(n-1)*(n-2)/6;
 if(cost<bound){bound=cost;choices=x;need=h;}}
 if(choices===null){if(k<best){best=k;out=[]}out.push(B);return;}
 function pick(S,n,t){if(n===0){go(B|t,k+need);return;}while(S){const x=S&-S;S^=x;pick(S,n-1,t|x)}}
 pick(choices,need,0);
}
go(0,0);
return {total,best,solutions:out.length,nodes,bank:Q.filter((_,i)=>out[0]>>i&1).map(q=>q[0]),extrasHist:out.reduce((a,m)=>(a[pc(m&~C)]=(a[pc(m&~C)]||0)+1,a),{})};
}
function adaptive(hy,names,kmin,kmax){
let {A}=hy,Q=names.flatMap(k=>hy[k].map(([i,...v])=>[k+i,v])),m=Q.length,U=(1<<20)-1,V=(1<<m)-1;
const mask=Q.map(([_,v])=>[...new Set(v)].map(x=>v.reduce((a,w,i)=>w===x?a|1<<i:a,0)));
const labels=[...new Set(A.map(x=>x.y))].map(y=>A.reduce((v,a,i)=>a.y===y?v|1<<i:v,0)),pairs=[];
for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(A[i].y!==A[j].y){
 let d=Q.reduce((s,[_,v],k)=>v[i]!==v[j]?s|1<<k:s,0);pairs.push([1<<i,1<<j,d]);}
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let H=kmin;H<=kmax;H++){
 let mem=new Set(),n=0,chosen=null;
 function go(a,b,Q,h){
  let l=a|b;if(labels.some(x=>(l&~x)===0))return true;
  if(!h)return false;
  for(const [i,j,d] of pairs)if((l&i)&&(l&j)){
   let cost=1+Number(!!(a&i))+Number(!!(a&j));let z=d&Q;
   if(cost>h||!z||(cost>=2&&!(z&(z-1)))||(cost===3&&pop(z)<3))return false;
  }
  const key=(BigInt(Q)<<44n)|(BigInt(a)<<24n)|(BigInt(b)<<4n)|BigInt(h);
  if(mem.has(key))return false;n++;
  let todo=Q,C=[],uniq=new Set();while(todo){let bit=todo&-todo;todo^=bit;let j=31-Math.clz32(bit),P0=mask[j].map(x=>x&l).filter(Boolean).sort((x,y)=>x-y);
   if(P0.length<2)continue;const p=P0.join(',');if(uniq.has(p))continue;uniq.add(p);
   let S=P0.map(x=>[a&x, (a&~x)|(b&x)]);S.push([0,a]);
   S=S.filter(([x,y])=>x||y).sort((X,Y)=>(3*pop(Y[0])+pop(Y[1]))-(3*pop(X[0])+pop(X[1])));
   C.push([bit,S,S.map(([x,y])=>3*pop(x)+pop(y)).reduce((r,t)=>r+t*t,0),j]);}
  C.sort((a,b)=>a[2]-b[2]);
  for(const [bit,S,_,j] of C)if(S.every(([x,y])=>go(x,y,Q^bit,h-1))){if(h===H)chosen=j;return true;}
  mem.add(key);return false;
 }
 const ok=go(U,0,V,H);text({names,H,ok,n,chosen:chosen===null?null:Q[chosen][0]});if(ok)break;
}
}
for(const types of [["O","G"],["O","P"],["O","G","P"]]){
 const list=types.map(k=>hy[k].map(([a,...v])=>[k+a,...v]));
 console.log(types,solve(hy,list),solve(hy,list,2));
}
adaptive(hy,["O","G"],6,7); adaptive(hy,["O","G","P"],6,7);
```
