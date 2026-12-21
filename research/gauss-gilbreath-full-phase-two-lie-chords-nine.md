# Two false reports on the twenty-tape chord bank: exact adaptive cost nine

For the same finite phase as [the one-lie chord frontier](https://github.com/eliottcassidy2000/math/blob/c3a138015f4dd1fe15be73f33473d038a942c65f/research/gauss-gilbreath-full-phase-secant-budget-frontier.md), allow two independent false answers, no rereads, and the full bank of 55 nonconstant physical occupancy and indexed chord queries. Output rejection or the mod-3 label. The exact adaptive cost is **nine reports**. One optimal first read asks occupancy at +36. In the [analogue without chords](https://github.com/eliottcassidy2000/math/blob/7d93cb22a02e81e9f1196f7a29d8d2b152e16a0a/research/erdos-gilbreath-full-phase-two-lie-adaptive-eleven.md) the exact budget was eleven.

Track three disjoint candidate sets indexed by the number of mismatches already used. For a fiber X of a possible report, the k-mismatch set becomes its intersection with X together with the complement of X in the previous set. This includes a potentially reported value which agrees with no tape. For any pair of live tapes of different outputs, the remaining horizon and the number of unread reports separating them must both exceed the sum of their remaining lie budgets. Otherwise an adversary can answer on distinguishing reports by spending a mismatch on only one of the two tapes, keeping both possible. This is a necessary pruning condition only; the full minimax still tries all remaining useful partitions and response branches. Reports inducing the same partition of the live tapes are interchangeable. The decision replay rejects depth eight and accepts nine. The runs expand 473,209 and 502,302 states respectively with the ordering below. This is independent report corruption, not shared endpoint corruption.

```js
const text=console.log;
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78], A=[];
for(let m=0;m<1<<14;m++){
 let t=W.filter((_,j)=>j===0||j===15||((m>>(j-1))&1));
 let g=t.slice(1).map((x,i)=>(x-t[i])/2);
 if(g.length<5||g.some(x=>x>6)||g.slice(4).some((x,i)=>(x+g[i])%2===0))continue;
 let d=g;for(let k=0;k<4;k++)d=d.slice(1).map((v,j)=>Math.abs(v-d[j]));
 A.push({t,y:d.every(v=>v===1)?(g[2]-g[5]+300)%3:-1});
}
const O=W.map(w=>[w,...A.map(a=>+a.t.includes(w))]).filter(v=>new Set(v.slice(1)).size>1), S=[];
for(let i=0;i<=10;i++)for(let j=i+1;j<=10;j++){
 const v=A.map(a=>a.t[j]-a.t[i]);
 if(new Set(v).size>1)S.push([i+':'+j,...v]);
}
const hy={A,O,S};
function decide(hy,H){
 const {A}=hy,Q=["O","S"].flatMap(k=>hy[k].map(([i,...v])=>[k+i,v]));
 const U=(1<<A.length)-1,V=(1n<<BigInt(Q.length))-1n;
 const mask=Q.map(([_,v])=>[...new Set(v)].map(x=>v.reduce((a,w,i)=>w===x?a|1<<i:a,0)));
 const labels=[...new Set(A.map(x=>x.y))].map(y=>A.reduce((v,a,i)=>a.y===y?v|1<<i:v,0)),pairs=[];
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i].y!==A[j].y)
  pairs.push([1<<i,1<<j,Q.reduce((s,[_,v],k)=>v[i]!==v[j]?s|1n<<BigInt(k):s,0n)]);
 const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
 function sizeAtLeast(x,n){while(n--){if(!x)return false;x&=x-1n;}return true;}
 const mem=new Set();let count=0,first=null;
 function go(a,Q0,h){
  let l=a[0]|a[1]|a[2];if(labels.some(x=>(l&~x)===0))return true;
  if(!h)return false;
  const levels=new Int8Array(A.length);
  for(let k=0;k<3;k++)for(let z=a[k];z;z&=z-1)levels[31-Math.clz32(z&-z)]=2-k;
  for(const [i,j,d] of pairs)if((l&i)&&(l&j)){
   let cost=1+levels[31-Math.clz32(i)]+levels[31-Math.clz32(j)];
   if(cost>h||!sizeAtLeast(d&Q0,cost))return false;
  }
  let key=Q0;for(const v of a)key=(key<<20n)|BigInt(v);
  key=(key<<8n)|BigInt(8*h);
  if(mem.has(key))return false;count++;
  let todo=Q0,C=[],uniq=new Set();
  while(todo){let bit=todo&-todo;todo^=bit;let j=bit.toString(2).length-1;
   let P=mask[j].map(x=>x&l).filter(Boolean).sort((x,y)=>x-y);
   if(P.length<2)continue;const p=P.join(",");if(uniq.has(p))continue;uniq.add(p);
   let S=P.concat(0).map(x=>a.map((v,k)=>(v&x)|(k?a[k-1]&~x:0)));
   S=S.filter(x=>x.some(Boolean)).map(x=>[x,5*pop(x[0])+3*pop(x[1])+pop(x[2])]).sort((a,b)=>b[1]-a[1]);
   C.push([bit,S,S.reduce((r,[_,v])=>r+v*v,0),j]);
  }
  C.sort((a,b)=>a[2]-b[2]);
  for(const [bit,S,_,j] of C)if(S.every(([x])=>go(x,Q0^bit,h-1))){
   if(h===H)first=Q[j][0];return true;
  }
  mem.add(key);return false;
 }
 return [go([U,0,0],V,H),count,first];
}
const a=decide(hy,8),b=decide(hy,9);
if(a[0]||!b[0]||b[2]!=="O36")throw Error(JSON.stringify({a,b}));
text({a,b});
```
