# Chords give the exact one-lie budget frontier

For the same twenty-tape phase and independent report-fault model as the [hybrid occupancy/half-gap result](https://github.com/eliottcassidy2000/math/blob/16260b975b89cf86b2d3edd3b756a10019b5ce32/research/gauss-gilbreath-full-phase-hybrid-one-lie.md), allow the indexed chord reports S(i,j)=p_j−p_i, 0≤i<j≤10, with p_0 the root and p_i the i-th subsequent prime. Every tape has these sites. Permit each named chord and each physical occupancy test at most once. A single false answer may affect either type. The exact target is rejection or the accepted mod-3 label.

| Allowed chord count | Fixed minimum total | Adaptive minimum total |
| --- | ---: | ---: |
| 0 or 1 | impossible | impossible |
| 2 | impossible | 7 |
| 3 | 10 | 6 |
| 4 or 5 | 9 | 6 |
| At least 6 | 8 | 6 |

The adaptive cap is per branch. Without occupancy at all, the unrestricted minima are still eight fixed and six adaptive. Thus occupancy reduces the number of expensive chord reads, but not the best possible total. The gap-only hybrid previously needed eleven fixed and seven adaptive.

A fixed optimum uses occupancy at +18 and +22 and six chords: (1,3),(1,5),(1,6),(2,5),(2,6),(5,6). At most three chords can be used if the total is ten, for example occupancy at 6,10,18,22,40,42,46 plus (1,3),(2,5),(5,6). An optimal six-read hybrid with at most three chords can start at occupancy +36; the chord-only variant can start with chord (0,5).

## Exact certification

Every cross-output pair needs distance at least three in a fixed bank. Branch on a deficient pair and add the required number of reports from its difference list, as in the earlier fixed proof. At each node reject when the chord count exceeds the cap. The exhaustive fixed search gives 33 optimal ten-report banks using at most three chords, 89 optimal nine-report banks using at most four chords, and 72 optimal eight-report banks using at most six chords. Across the full bank there are 603 optimal eight-report lists, 195 of them chord-only.

Adaptive states are the zero-mismatch and one-mismatch tape bitsets, the unread reports and the remaining chord cap. Response updates and the cross-pair horizon lower bound are the same as in the hybrid proof. Report partitions may be identified only **within one cost class** (occupancy versus chord) when a chord cap is in force. Testing cap one out to depth eleven exhausts the ten nonconstant occupancies and the one permitted chord, proving impossibility. At cap two the six-read state fails and the seven-read state wins; at cap three the six-read state wins and no strategy, even without cap or with all chords, finishes within five.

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
function solve(hy, lists, limitExtra=Infinity){
const {A,O,P,G}=hy,Q=lists.flat(),total=Q.length,base=O.length, pc=m=>{let s=0;while(m){m&=m-1n;s++}return s},diff=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i].y!==A[j].y){let m=0n;for(let q=0;q<Q.length;q++)if(Q[q][i+1]!==Q[q][j+1])m|=1n<<BigInt(q);diff.push(m)}
const D=[...new Set(diff)].sort((a,b)=>pc(a)-pc(b)).filter((m,i,L)=>!L.slice(0,i).some(o=>(m&o)===o));
if(D.some(m=>pc(m)<3))return null;
const C=(1n<<BigInt(base))-1n;let best=total+1,out=[],seen=new Set(),nodes=0;
function go(B,k){
 if(k>best||pc(B&~C)>limitExtra||seen.has(B))return;seen.add(B);nodes++;
 let choices=null, need=0,bound=Infinity;
 for(const d of D){const have=pc(d&B);if(have>=3)continue;const x=d&~B,n=pc(x),h=3-have;if(k+h>best)return;
 const cost=h===1?n:h===2?n*(n-1)/2:n*(n-1)*(n-2)/6;
 if(cost<bound){bound=cost;choices=x;need=h;}}
 if(choices===null){if(k<best){best=k;out=[]}out.push(B);return;}
 function pick(S,n,t){if(n===0){go(B|t,k+need);return;}while(S){const x=S&-S;S^=x;pick(S,n-1,t|x)}}
 pick(choices,need,0n);
}
go(0n,0);
return {total,best,solutions:out.length,nodes,bank:Q.filter((_,i)=>(out[0]??0n)>>BigInt(i)&1n).map(q=>q[0]),extrasHist:out.reduce((a,m)=>(a[pc(m&~C)]=(a[pc(m&~C)]||0)+1,a),{})};
}
function adaptive(hy,names,kmin,kmax,Bmax){
let {A}=hy,Q=names.flatMap(k=>hy[k].map(([i,...v])=>[k+i,v])),m=Q.length,U=(1<<20)-1,V=(1n<<BigInt(m))-1n;
const mask=Q.map(([_,v])=>[...new Set(v)].map(x=>v.reduce((a,w,i)=>w===x?a|1<<i:a,0)));
const labels=[...new Set(A.map(x=>x.y))].map(y=>A.reduce((v,a,i)=>a.y===y?v|1<<i:v,0)),pairs=[];
for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(A[i].y!==A[j].y){
 let d=Q.reduce((s,[_,v],k)=>v[i]!==v[j]?s|1n<<BigInt(k):s,0n);pairs.push([1<<i,1<<j,d]);}
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let H=kmin;H<=kmax;H++){
 let mem=new Set(),n=0,chosen=null;
 function go(a,b,Q,h,d0){
  let l=a|b;if(labels.some(x=>(l&~x)===0))return true;
  if(!h)return false;
  for(const [i,j,d] of pairs)if((l&i)&&(l&j)){
   let cost=1+Number(!!(a&i))+Number(!!(a&j));let z=d&Q;
   if(cost>h||!z||(cost>=2&&!(z&(z-1n)))||(cost===3&&!(z&(z-1n)&((z&(z-1n))-1n))))return false;
  }
  const key=(BigInt(Q)<<48n)|(BigInt(a)<<28n)|(BigInt(b)<<8n)|(BigInt(h)<<4n)|BigInt(d0);
  if(mem.has(key))return false;n++;
  let todo=Q,C=[],uniq=new Set();while(todo){let bit=todo&-todo;todo^=bit;let j=bit.toString(2).length-1,P0=mask[j].map(x=>x&l).filter(Boolean).sort((x,y)=>x-y);
   if((j>=hy.O.length&&!d0)||P0.length<2)continue;const p=String(j>=hy.O.length)+':'+P0.join(',');if(uniq.has(p))continue;uniq.add(p);
   let S=P0.map(x=>[a&x, (a&~x)|(b&x)]);S.push([0,a]);
   S=S.filter(([x,y])=>x||y).sort((X,Y)=>(3*pop(Y[0])+pop(Y[1]))-(3*pop(X[0])+pop(X[1])));
   C.push([bit,S,S.map(([x,y])=>3*pop(x)+pop(y)).reduce((r,t)=>r+t*t,0),j]);}
  C.sort((a,b)=>a[2]-b[2]);
  for(const [bit,S,_,j] of C)if(S.every(([x,y])=>go(x,y,Q^bit,h-1,d0-Number(j>=hy.O.length)))){if(h===H)chosen=j;return true;}
  mem.add(key);return false;
 }
 const ok=go(U,0,V,H,Bmax);text({names,Bmax,H,ok,n,chosen:chosen===null?null:Q[chosen][0]});if(ok)break;
}
}
const lists=["O","S"].map(k=>hy[k].map(([a,...v])=>[k+a,...v]));
for(const e of [2,3,4,5,6,55])console.log(e,solve(hy,lists,e));
adaptive(hy,["O","S"],11,11,1);
adaptive(hy,["O","S"],6,7,2);
adaptive(hy,["O","S"],5,6,3);
adaptive({...hy,O:[]},["S"],5,6,6);
```
This changes the readout alphabet, not the underlying prime realization obligation. In particular, a coherent error on one physical endpoint shared by several chords is not the independent one-report fault considered here.
