# A seven-flag two-axis exit and the cheaper last selector step

The [two-axis decagon transport](https://github.com/eliottcassidy2000/math/commit/9e4a22014aa6a59d087452608baf871c62aac0e2) and the [one-mark catalogue](https://github.com/eliottcassidy2000/math/commit/76715b5daf3179159d248ca5ddd57a94a3213a08) leave two separate questions. How small can a genuine joint exit be? And how much can one save by omitting renewal on the final step?

## Exact small joint-exit catalogue

Use a chordless boundary with minimum fills at the one-triangle-per-flag floor. The entrance is an axis event at a boundary flag. An eligible two-axis exit consists of axis events at two other flags; their axes are distinct and both differ from the entrance axis. Their triangles must intersect, so they lie in a single two-axis chart. Each exit event occurs in at least two minima, but the joint exit occurs in exactly one minimum, which does not use the entrance. The packet \((s,m)\) counts all minima with and without the entrance.

The following table is complete at **at most four active axes and at most 15 flags**:

| Minimum flags | Active axes | Packets |
|--:|--:|:--|
| 7 | 3 | (3,3) |
| 9 | 4 | (4,4) |
| 10 | 4 | (2,2), (3,6), (6,3) |
| 14 | 4 | (4,12), (8,8), (12,4) |

In every chart in this census, at least one individual exit event occurs in some entrance fill, even though their conjunction never does. At the septagon and nonagon sizes of the first two rows, **both** individual events occur in entrance fills. The other displayed packets have exactly one of the exit events overlap the entrance. Thus no such small chart admits a genuine joint exit made of two individually entrance-disjoint events.

Here is the smallest port, with one frozen position retained and axes numbered from zero. Its boundary and six axis words are:

    0001 0010 1002 1020 2000 2011 2022
    0230023  3200232  3200323  3002032  0032223  0032332

Enter at \((0010,2)\), and mark the joint exit \((0001,0)\), \((2000,3)\). Individually the exit events occur three and two times. They occur together only in the last fill. The two exit triangles meet at 2001, so deleting them from this fill leaves the five unmarked boundary flags with seam mask \(\{1001,2002\}\).

The punctured problem has exactly one five-triangle fill. Each triangle can meet at most one of the five chordless old flags, giving the lower bound. Adding the two exit triangles to any floor fill recovers the original boundary. If a punctured fill already used one of those triangles, XOR addition would yield fewer than seven triangles, contradicting the original floor. Thus completion is a bijection with original minima using the joint exit, proving uniqueness. This is a genuine short port, but it does not turn a two-mark exit into a renewed one-mark input.

## The last step does not need to renew

When constructing an unmarked target count, the very last step may use **any** entrance event with positive multiplicity, even if no exit renews it. Reclassify the same 4,794 rooted charts under this rule. There are 52 distinct triples \((s,m,\text{active axes})\) and 14 distinct unmarked seed count/axis combinations. For target \(n\), try each terminal packet satisfying \(n=sN+m\) with \(N\ge1\), using the [exact one-mark optimizer](https://github.com/eliottcassidy2000/math/commit/76715b5daf3179159d248ca5ddd57a94a3213a08) for its renewable predecessor. Also compare an unmarked seed with no gluing. At the same module bound and with the same unique-fill arm, the exact terminal costs are:

| Count | With renewal on the last step | Without renewal on the last step |
|--:|:--|:--|
| 7 | 21 flags / 9 axes | 21 / 9 |
| 21 | 30 / 10 | **22 / 9** |
| 127 | 61 / 21 | **45 / 15** |
| 1,000,000,007 | 206 / 69 | 206 / 69 |

For 21, use \(6\cdot3+3\) with the ten-flag packet in the joint-exit table. For 127 use \(3\mapsto20\mapsto127\): first use the renewable packet \((3,11)\), then the 14-flag terminal packet \((6,7)\). Its count comes from the entrance at \((1210,1)\) in the chart

    0001 0010 1000 1012 1102 1111 1210 1222 2011 2020 2110 2122 2200 2221

These optimizations only concern the specified selector construction, not all realizations or all minimum-fill budgets. In particular a non-floor construction for 21 and an exactly-one-per-flag construction count different resources.

## Shared replay

The rooted cut checks and XOR join are those of the earlier catalogue. Two candidate exit flags must differ exactly in the two distinct exit axes, which is equivalent to intersection of the axis triangles for chordless boundaries. The replay checks the joint and individual events literally, then reuses the same fill lists for the final-step optimizer.

```js
const D=4;
function perm(a){return a.length?a.flatMap(x=>perm(a.filter(y=>y!==x)).map(b=>[x,...b])):[[]];}
const P=perm([0,1,2]),mk=v=>1n<<BigInt(parseInt(v,3)),h=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
const tri=(q,j)=>[0,1,2].reduce((a,x)=>a|mk(q.slice(0,j)+x+q.slice(j+1)),0n);
function code(Q){
 let A=Q.map(x=>Array.from({length:D},(_,j)=>tri(x,j))), U=Q.reduce((a,x)=>a|mk(x),0n),M=new Map();
 function rec(a,b,z,s,i){if(a===b){i(z,s);return;} for(let j=0;j<D;j++)rec(a+1,b,z^A[a][j],s+j,i);}
 const cut=Q.length>>1;
 rec(0,cut,0n,"",(z,L)=>{let w=M.get(z);if(!w)M.set(z,[L]);else w.push(L);});
 let F=[];rec(cut,Q.length,0n,"",(z,R)=>{for(let L of M.get(z^U)??[])F.push(L+R);});
 
 return F;
}
const D0=Array.from({length:27},(_,i)=>i.toString(3).padStart(3,"0"));
const f=s=>[...s].reduce((v,j,i)=>((j!=="1")?v:0)^((j!=="0")?v<<(1<<i):0),1),Y=D0.map(f),ok=D0.map(x=>D0.map(y=>h(x,y)>=2));
const B=Array.from({length:10},()=>new Map());
B[0].set(0,[{L:[],m:0}]);
for(let a=1;a<=9;a++){
 function rec(L,i,w,m){
  if(L.length===a){let z=B[a].get(w);if(!z)B[a].set(w,[{L:L.slice(),m}]);else z.push({L:L.slice(),m});return;}
  for(let k=i;k<=27-(a-L.length);k++)if(L.every(j=>ok[j][k])){L.push(k);rec(L,k+1,w^Y[k],m|1<<k);L.pop();}
 }
 rec([],0,0,0);
}
const sym=[];for(let ix of perm([0,1,2]))for(let a of P)for(let b of P)for(let c of P){
 const D=[a,b,c];sym.push(D0.map(w=>1<<parseInt(ix.map((j,k)=>D[k][+w[j]]).join(""),3)));
}
const memo=new Map();
function iscan(X){
 if(memo.has(X.m))return memo.get(X.m);
 let can=sym.every(S=>X.L.reduce((a,j)=>a|S[j],0)>=X.m);
 memo.set(X.m,can);return can;
}

const engines=[(()=>{

const out={},seeds={},checks={};
function inspect(Q,F){
 const d=Array.from({length:4},(_,j)=>new Set(Q.map(w=>w[j])).size).filter(n=>n>1).length;
 const lists=Q.map((w,i)=>[0,1,2,3].map(a=>F.flatMap((f,j)=>f[i]===String(a)?[j]:[])));
 const count=v=>{let n=0;for(;v;v&=v-1)n++;return n;};
 const uniq=lists.flatMap((x,i)=>x.flatMap((b,a)=>b.length===1?[[i,a,b[0]]]:[]));
 if(uniq.length){
  const k=[F.length,d],old=seeds[k];
  if(!old||old.Q.length>Q.length)seeds[k]={Q,port:uniq[0].slice(0,2)};
 }
 for(let i=0;i<Q.length;i++)for(let a=0;a<4;a++){
  const b=lists[i][a],s=b.length,m=F.length-s;
  if(!s||!m)continue;
  const exit=uniq.find(([j,a,c])=>j!==i&&!b.includes(c));
  if(!exit)continue;
  const k=[s,m,d],old=out[k];
  if(!old||old.Q.length>Q.length)out[k]={Q,entrance:[i,a],exit:exit.slice(0,2)};
 }
}

return {inspect,out,seeds};
})(),
(()=>{

const out={},seeds={},checks={};

const oneSide={};
function inspect(Q,F){
 const d=Array.from({length:4},(_,j)=>new Set(Q.map(w=>w[j])).size).filter(n=>n>1).length;
 const L=Q.map((w,i)=>[0,1,2,3].map(a=>F.flatMap((f,j)=>f[i]===String(a)?[j]:[])));
 for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
  const diff=[0,1,2,3].filter(a=>Q[i][a]!==Q[j][a]);
  if(diff.length!==2)continue;
  for(const a of diff){
   const b=diff.find(x=>x!==a), X=L[i][a],Y=L[j][b];
   if(X.length<2||Y.length<2)continue;
   const K=X.filter(f=>Y.includes(f));if(K.length!==1)continue;
   for(let e=0;e<Q.length;e++)if(e!==i&&e!==j)for(let z=0;z<4;z++)if(z!==a&&z!==b){
    const T=L[e][z],s=T.length,m=F.length-s;if(!s||!m||T.includes(K[0]))continue;
    const k=[s,m,d], payload={Q,F,entrance:[e,z],exit:[[i,a],[j,b]],selected:K[0]};
    if(!out[k]||out[k].Q.length>Q.length)out[k]=payload;
    const sep=[X.some(f=>T.includes(f)),Y.some(f=>T.includes(f))].filter(Boolean).length;
    if(!oneSide[k+"|"+sep]||oneSide[k+"|"+sep].Q.length>Q.length)oneSide[k+"|"+sep]=payload;
   }
  }
 }
}

return {inspect,out,seeds,oneSide};
})(),
(()=>{

const out={},seeds={},checks={};

function inspect(Q,F){
 const d=Array.from({length:4},(_,j)=>new Set(Q.map(w=>w[j])).size).filter(n=>n>1).length;
 const k=[F.length,d];if(!seeds[k]||seeds[k].Q.length>Q.length)seeds[k]={Q};
 for(let i=0;i<Q.length;i++)for(let a=0;a<4;a++){
  const s=F.filter(f=>f[i]===String(a)).length;if(!s)continue;
  const k=[s,F.length-s,d];
  if(!out[k]||out[k].Q.length>Q.length)out[k]={Q,entrance:[i,a]};
 }
}

return {inspect,out,seeds};
})()];
const checks={};
for(let n=6;n<=15;n++){
 let checked=0;
 for(let a=0;a<=n/3;a++)for(let b=a;b<=Math.min(9,(n-a)/2);b++){const c=n-a-b;if(c>9||b===0)continue;
  for(const [s,L] of B[a]){
   const M=B[b].get(s),N=B[c].get(s);if(!M||!N)continue;
   for(let i=0;i<L.length;i++)if(iscan(L[i]))for(let j=0;j<M.length;j++)if(!(L[i].m&M[j].m))
    for(let k=b===c?j+1:0;k<N.length;k++)if(!((L[i].m|M[j].m)&N[k].m)){
     const Q=[L[i],M[j],N[k]].flatMap((X,j)=>X.L.map(v=>j+D0[v]));
     const F=code(Q);checked++;
     
     if(F.length)engines.forEach(e=>e.inspect(Q,F));
    }
  }
 }
 checks[n]=checked;
}


function optimizer(data){
const packets=Object.entries(data.out).map(([k,v])=>{const [s,m,d]=k.split(",").map(Number);return {s,m,d,c:v.Q.length+6,axes:d+2};});
const seeds=Object.entries(data.seeds).map(([k,v])=>{const [n,d]=k.split(",").map(Number);return {n,c:v.Q.length,axes:d};});
const ADD=packets.filter(x=>x.s===1);
const A=Array.from({length:20},()=>null);A[0]={c:0,axes:0,seq:[]};
function best(x,y){return !x||y.c<x.c||y.c===x.c&&y.axes<x.axes?y:x;}
for(let i=1;i<A.length;i++)for(const z of ADD)if(z.m<=i){
 const a=A[i-z.m];A[i]=best(A[i],{c:a.c+z.c,axes:a.axes+z.axes,seq:[...a.seq,[z.s,z.m]]});
}
const memo=new Map();
function solve(n){
 if(memo.has(n))return memo.get(n);
 let b=null;
 for(const seed of seeds)if(seed.n<=n){
  const k=n-seed.n;
  if(k<A.length)b=best(b,{c:seed.c+A[k].c,axes:seed.axes+A[k].axes,seed:seed.n,seq:A[k].seq});
  else {
   // Cost-only direct seed-plus-add path, then its least-axis mode (best +2 and +3).
   const r=k%2,i=(k-(r?3:0))/2;
   b=best(b,{c:seed.c+12*i+19*r,axes:seed.axes+5*i+6*r,seed:seed.n,seq:[],directRepeat:[i,r]});
  }
 }
 for(const z of packets)if(z.s>1)for(let k=0;k<2*z.s;k++){
  if((n-z.m-k)%z.s)continue;
  const m=(n-z.m-k)/z.s;if(m<1)continue;
  const a=solve(m);
  
  b=best(b,{c:a.c+z.c+A[k].c,axes:a.axes+z.axes+A[k].axes,seed:a.seed,directRepeat:a.directRepeat,seq:[...a.seq,[z.s,z.m],...A[k].seq]});
 }
 memo.set(n,b);return b;
}
return solve;
}
const [renew,two,terminal]=engines, optimal=optimizer(renew);
const T=Object.fromEntries(Object.entries(two.out).map(([k,v])=>[k,v.Q.length]));
const expected={"3,3,3":7,"4,4,4":9,"3,6,4":10,"6,3,4":10,"2,2,4":10,"4,12,4":14,"8,8,4":14,"12,4,4":14};
if(JSON.stringify(T)!==JSON.stringify(expected)||Object.keys(two.oneSide).some(k=>k.endsWith("|0"))||
   Object.keys(terminal.out).length!==52||Object.keys(terminal.seeds).length!==14)throw Error("port census");
function last(n) {
 const a=[];
 for(const [k,v] of Object.entries(terminal.seeds)){
  const [m,d]=k.split(",").map(Number);if(n===m)a.push([v.Q.length,d,"seed"]);
 }
 for(const [k,v] of Object.entries(terminal.out)) {
  const [s,m,d]=k.split(",").map(Number), k0=(n-m)/s;
  if(k0<1||!Number.isInteger(k0))continue;
  const z=optimal(k0);
  a.push([z.c+v.Q.length+6,z.axes+d+2,k,k0]);
 }
 return a.sort((a,b)=>a[0]-b[0]||a[1]-b[1])[0];
}
const results=[7,21,127,1000000007].map(n=>[n,last(n)]);
if(JSON.stringify(results.map(([n,v])=>[n,...v.slice(0,2)]))!=='[[7,21,9],[21,22,9],[127,45,15],[1000000007,206,69]]')
 throw Error("terminal optimization");
console.log(JSON.stringify({checks,results,ports:two.out}));
```
