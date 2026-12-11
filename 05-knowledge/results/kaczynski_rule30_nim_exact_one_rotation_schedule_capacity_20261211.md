# One full rotation schedule supports exactly six late Rule 30 reads

The [24-time pair graph](rule30_nim_late_phase_incompatibility_matching_20261211.md), the [three-schedule optimum for its unique maximum family](kaczynski_rule30_nim_three_rotation_schedules_for_24_late_reads_20261211.md), and the [two-schedule 17-time cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796976517394139) leave the one-schedule slice. At cyclic width eight, with all 255 nonzero Nim weights and one rotation per time:

* **Exactly six** reads are possible among all 40 late times. An example by time and left rotation is (17,0),(23,0),(32,5),(40,3),(45,7),(48,0).
* **Exactly five** are possible if restricted to the unique 24-time maximally compatible family. An example is (17,0),(23,2),(40,5),(45,1),(48,2).
* Among all late times there are 36 maximizing six-time sets, and 40 maximizing labeled schedules modulo common rotation. Within the 24-time family there are 120 maximizing five-time sets and 224 normalized schedules. Modulo the additional translation +10 on the late 40-clock, these counts become 9 time-set orbits and 10 labeled orbits in the first case, and 30 and 56 in the second.

These are pairwise-uniformity claims with the same independent initial rows and no refresh. They do not imply joint independence. A set optimal for one schedule need not extend to the all-schedules 24-family: in fact no six-time one-schedule set does.

## Proof and finite certificate

For any ordered pair of times h<k, compute the set G_(h,k) of relative rotations r such that the full weight bank kills every normalized nonzero-output-mask Walsh pair. Joint marginal axes are tested separately. Use the exact Walsh criterion from the preceding work. Make a graph with vertices (h,r_h), where h is a late time and r_h∈Z/8. Put an edge between distinct times h<k precisely when r_k−r_h belongs to G_(h,k). A clique is exactly a family of pairwise independent reads under one assignment, not merely a collection whose pairs are each realizable by *some* assignment.

There is a common rotation gauge. Anchor the smallest chosen time at rotation zero and only look at larger times afterward. A greedy coloring of the candidate induced graph gives a safe upper bound on the number of further clique vertices. Process the candidate list from the largest color down, including the current vertex or deleting it. The finite calculation below uses this simple exhaustive search, keeping equality branches for the count. The 24-family search visits 868 nodes and the all-times search visits 1,016. The verification computes its graph directly from integer sign tests.

```js
const p=new Uint8Array(256);for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let b=0;for(let i=0;i<8;i++)b|=p[mul(w,1<<i)&a]<<i;return b;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
let f=Array.from({length:256},(_,x)=>x);
const A=[];
for(let h=0;h<56;h++){
 if(h>=16){
  const v=new Uint32Array(256*8);
  for(let a=0;a<256;a++)for(let x=0;x<256;x++)v[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
  A[h]=v;
 }
 f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
const all=Array.from({length:40},(_,i)=>16+i);
const S24=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const good=Array.from({length:56},()=>new Int32Array(56));
for(let h of all){
 if(!Array.from({length:255},(_,i)=>T[i+1][1]).some(a=>
   A[h].slice(8*a,8*a+8).reduce((s,x)=>s+pop(x),0)===128))
  throw Error("marginal");
 for(let k of all)if(k>h){
  let m=0;
  for(let r=0;r<8;r++){
   let ok=true;
   for(let a=0;a<256&&ok;a++){
    let any=false;
    for(let w=1;w<256&&!any;w++){
     const x=T[w][a]*8,y=rot(T[w][1],r)*8;let z=0;
     for(let i=0;i<8;i++)z+=pop(A[h][x+i]^A[k][y+i]);
     any=z===128;
    }
    if(!any)ok=false;
   }
   if(ok)m|=1<<r;
  }
  good[h][k]=m;
 }
}
function solve(S){
 const N=8*S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i)), id=new Map(B.map((v,i)=>[v,i])), g=Array(N).fill(0n);
 for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)
  for(let x=0;x<8;x++)for(let y=0;y<8;y++)if(good[S[i]][S[j]]>>((y-x)&7)&1){
   const a=8*i+x,b=8*j+y;g[a]|=B[b];g[b]|=B[a];
  }
 let best=0, nodes=0, sol=[];
 function expand(P,path){
  nodes++;
  if(!P){
   if(path.length>best){best=path.length;sol=[];}
   if(path.length===best)sol.push(path.map(i=>[S[i>>3],i&7]).sort((a,b)=>a[0]-b[0]));
   return;
  }
  const vs=[],cs=[];let rest=P,c=0;
  while(rest){
   c++;let Q=rest;
   while(Q){let w=Q&-Q,i=id.get(w);vs.push(i);cs.push(c);rest^=w;Q&=~(w|g[i]);}
  }
  for(let k=vs.length-1;k>=0;k--){
   if(path.length+cs[k]<best)return;
   let v=vs[k];P^=B[v];path.push(v);expand(P&g[v],path);path.pop();
  }
 }
 for(let i=0;i<S.length;i++)expand(g[i*8]&~((1n<<BigInt(8*(i+1)))-1n),[i*8]);
 function canon(s,labels){
  return [0,10,20,30].map(d=>{
   const q=s.map(([t,r])=>[16+(t-16+d)%40,r]).sort((a,b)=>a[0]-b[0]),u=q[0][1];
   return q.map(([t,r])=>labels?t+":"+((r-u)&7):t).join(",");
  }).sort()[0];
 }
 return [best,nodes,sol.length,new Set(sol.map(q=>q.map(a=>a[0]).join(","))).size,
         new Set(sol.map(q=>canon(q,true))).size,new Set(sol.map(q=>canon(q,false))).size];
}
if(String(solve(S24))!=="5,868,224,120,56,30"||String(solve(all))!=="6,1016,40,36,10,9")
 throw Error("one-schedule clique census");
```
