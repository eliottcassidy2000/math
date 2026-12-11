# The Rule 30–Nim row-erasure frontier holds at every dyadic width

[Cauchy's exact width-16 frontier](cauchy_rule30_nim_width16_complete_row_erasure_frontier_20261211.md) lifts to the whole dyadic family. Use distinct weights from the **same fixed bank 1,...,16** at every dyadic word width n≥8, and take independent uniform cyclic rows. Compute both the old and the one-step Rule 30 scalar using the retained rows. For erasures chosen independently of the rows' values, the minimum installed bank guaranteed to work **simultaneously at every such width** is:

| erased rows | minimum | one universal bank |
|---:|---:|:---|
| 0 | 7 | 1,2,4,6,7,8,9 |
| 1 | 10 | 1,2,4,5,6,7,9,10,11,12 |
| 2 | 12 | 2,3,4,5,6,7,8,9,10,11,13,16 |
| 3 | 15 | 1 through 15 |
| 4 | impossible | even 1 through 16 fails at width 16 |

For any given retained bank certified below, the two readouts are exactly joint uniform, not merely uncorrelated. The lower bounds for simultaneous universality follow from the width-16 exact census; we do not assert that the same lower bounds hold separately at every width. This concerns a rectangular collection of sufficiently many independent rows, not a width-eight square with twelve available rows.

There is a genuine role for the largest weight. If restricted to the **bottom field bank 1,...,15**, the simultaneous frontier is 7,10,13,15,impossible. A universal 13-row bank for two erasures is 1,2,3,4,5,6,7,8,9,10,12,13,14. In fact two-erasure bottom-field banks with twelve rows fail at every width divisible by four, by repeating a bad four-bit Walsh mask.

## Why one mixed tower level suffices

For weights below 16, multiplication and its transpose act independently on consecutive four-bit blocks. The [seven-row all-width proof](kaczynski_rule30_nim_seven_row_bank_all_widths_20261211.md) constructed the graph of candidate pairs (s,t) of four-bit Walsh states, retaining only triple transitions that pass all interior odd-path radical tests. Every global Walsh witness gives a closed walk, so deleting vertices without incoming or outgoing arcs is safe.

If 16 remains, build this graph first for the other weights and peel it. If it leaves only zero there is nothing to do. Otherwise weight 16 is α in the next quadratic extension, α²=α+8. Right multiplication on raw block coefficients is (x,y)↦(8y,x+y); its transpose on Walsh masks is (a,b)↦(b,M₈ᵀ a+b), over F₂. Thus treat two four-bit blocks as one eight-bit chunk. Two consecutive chunks (s,t) and (u,v) can meet only if the original peeled graph has both transitions (s,t)→(t,u)→(u,v). Impose the same interior odd-path tests at weight 16 on the transformed chunks, pairs of chunks, and triples of chunks. Peel the resulting pair graph. This is again a necessary finite graph criterion; no sufficiency of a local radical test is presumed.

All 66 two-erasure slices of the mixed twelve-row bank pass: 54 already peel to zero in the four-bit graph and 12 use the extra eight-bit step. The other three frontier banks pass on all 1, 10, and 455 maximal-erasure slices. The bottom 13-row bank passes on all 78 slices. Adding back independent rows preserves exact joint uniformity.

## Compact replay

This is standalone JavaScript. Each state is (b,a) with output mask first; L(b)=b xor its left and right translates is the Rule 30 linear term. The routine inside only reads odd components whose endpoints lie strictly inside a displayed interval. At a cyclic seam the interval is periodically unwrapped. Such a bounded component still represents a genuine path of the masked cycle. For the width-four lower test one instead uses every exact cyclic radical, including the two parity classes for all edges present.

```js
const F=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
function mul(a,b){
 const x=a&3,y=a>>2,z=b&3,w=b>>2;
 const lo=F[x][z],hi=F[y][w],mix=F[x^y][z^w];
 return (lo^F[2][hi])|((mix^lo)<<2);
}
function par(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
const T=Array.from({length:16},(_,w)=>Array.from({length:16},(_,v)=>
 [0,1,2,3].reduce((a,k)=>a|(par(mul(w,1<<k)&v)<<k),0)));
function inside(b,a,n){
 const c=a^b^(b<<1)^(b>>1);let s=0;
 for(let j=0;j<n;j++)if(j===n-1||!(b>>j&1)){
  if(s>0&&j<n-1&&!((j-s)&1)){
   let z=0;for(let i=s;i<=j;i+=2)z|=1<<i;
   if(par(c&z))return false;
  }s=j+1;
 }return true;
}
function peel(g){
 let live=new Set(g.keys());
 for(;;){
  const entry=new Set();
  for(let k of live)for(let j of g.get(k))if(live.has(j))entry.add(j);
  const next=new Set([...live].filter(k=>entry.has(k)&&g.get(k).some(j=>live.has(j))));
  if(next.size===live.size)return live;
  live=next;
 }
}
function join(s,t){return (s<<8)|t;}
function cert(B){
 const W=B.filter(w=>w<16);
 const S=Array.from({length:256},(_,i)=>i).filter(s=>
  W.every(w=>inside(T[w][s>>4],T[w][s&15],4)));
 const edges=new Map(S.map(s=>[s,S.filter(t=>W.every(w=>
  inside(T[w][s>>4]|(T[w][t>>4]<<4),T[w][s&15]|(T[w][t&15]<<4),8)))]));
 const g=new Map(S.flatMap(s=>edges.get(s).map(t=>[join(s,t),
  edges.get(t).filter(u=>W.every(w=>inside(
   T[w][s>>4]|(T[w][t>>4]<<4)|(T[w][u>>4]<<8),
   T[w][s&15]|(T[w][t&15]<<4)|(T[w][u&15]<<8),12)))
  .map(u=>join(t,u))])));
 const live=peel(g), zero=L=>L.size===1&&L.has(0);
 if(zero(live))return 0;
 if(!B.includes(16))throw Error("four-bit certificate failed");
 function trans(k){
  const s=k>>8,t=k&255;
  return [t>>4|((T[8][s>>4]^(t>>4))<<4),
          (t&15)|((T[8][s&15]^(t&15))<<4)];
 }
 const chunks=new Map([...live].map(k=>[k,trans(k)]).filter(([,v])=>inside(...v,8)));
 const nxt=new Map([...chunks].map(([k,[b,a]])=>[k,
  g.get(k).filter(j=>live.has(j)).flatMap(j=>g.get(j).filter(l=>{
   if(!chunks.has(l))return false;
   const [B,A]=chunks.get(l);return inside(b|(B<<8),a|(A<<8),16);
  }))]));
 const h=new Map([...nxt].flatMap(([k,list])=>list.map(l=>{
  const [b,a]=chunks.get(k),[B,A]=chunks.get(l);
  return [(k<<16)|l,nxt.get(l).filter(m=>{
   const [C,E]=chunks.get(m);return inside(b|(B<<8)|(C<<16),a|(A<<8)|(E<<16),24);
  }).map(m=>(l<<16)|m)];
 })));
 if(!zero(peel(h)))throw Error("mixed certificate failed");
 return 1;
}
const All=Array.from({length:15},(_,i)=>i+1);
const work=[
 [[1,2,4,6,7,8,9],0,1,0],
 [[1,2,4,5,6,7,9,10,11,12],1,10,0],
 [[2,3,4,5,6,7,8,9,10,11,13,16],2,66,12],
 [[1,2,3,4,5,6,7,8,9,10,12,13,14],2,78,0],
 [All,3,455,0]
];
for(const [B,e,N,M] of work){
 let count=0,mixed=0;
 function visit(i,j,L){
  if(j===0){count++;mixed+=cert(L.concat(B.slice(i)));return;}
  if(B.length-i<j)return;
  visit(i+1,j-1,L);visit(i+1,j,L.concat(B[i]));
 }
 visit(0,e,[]);
 if(count!==N||mixed!==M)throw Error("erasure census mismatch");
}
function cycRad(b){
 if(b===15)return [5,10];
 let k=0;while(b>>k&1)k++;
 let out=[],z=0,e=true;
 for(let j=1;j<=4;j++){
  let l=(k+j)%4;if(e)z|=1<<l;
  if(!(b>>l&1)){if(e)out.push(z);z=0;e=true;}else e=!e;
 }return out;
}
const forbidden=[];
for(let b=1;b<16;b++)for(let a=0;a<16;a++){
 let m=0;
 for(let w=1;w<=15;w++){
  let y=T[w][b],x=T[w][a];
  let ell=x^y^((y<<1|y>>3)&15)^((y>>1|y<<3)&15);
  if(cycRad(y).every(z=>!par(ell&z)))m|=1<<(w-1);
 }
 forbidden.push(m);
}
const hw=x=>x?1+hw(x&(x-1)):0;
for(let m=1;m<32768;m++)if(hw(m)===12&&!forbidden.some(f=>hw(m&~f)<=2))
 throw Error("unexpected robust 12-row bottom bank");
```

In the last check, a bad four-bit Walsh pair can be repeated across every four-bit block. Each transformed mask repeats as well. If some edge is absent, the odd paths and their linear constraints repeat. If every edge is present, the two parity constraints on the whole cycle are sums of the corresponding constraints in the four-bit period, so they again pass. Thus the bottom-field obstruction lifts rather than being an artifact of the smallest board.
