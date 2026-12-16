# Directional errors on the physical shift-15 flags

The [normalized directional sunflower](https://github.com/eliottcassidy2000/math/commit/9b13000f3f3e244cea6468b65533acb73bfaab04) is not the physical CRT game: complementing any flag changes the meaning of a false alarm and a hidden loss. This note uses the raw loss words for the two 561 profiles and the mixed-report-optimal 562 profile in the [joint frontier](https://github.com/eliottcassidy2000/math/commit/2e6fcef1370cdbc0cfda7006b5b22f257f07118c). We price these three banks as supplied, not all profiles that could be redesigned for directional faults.

Let f count false alarms (true 0 reported 1), g hidden losses (true 1 reported 0), and e located missing reports. There are four actual bucket losses. For f+g=2:

| Pinned bank | e | Adaptive at (f,g)=(2,0), (1,1), (0,2) | Fixed |
|---|---:|---|---:|
| either 561 profile | 0 | 4, 5, 6 | 6 |
| either 561 profile | 1 | 8, 10, 12 | 13 |
| 562 profile | 0 | 3, 3, 3 | 3 |
| 562 profile | 1 | 6, 6, 6 | 7 |

With e=2 all three banks are infeasible for every listed split. The equal fixed cost across direction splits is not an approximation. Every minimal fatal collection here is a pair of worlds. If the read restriction sees p positions of type 0/1 and q of type 1/0 between a pair, their common transcripts exist iff (p−f−g)_+ + (q−f−g)_+ <= e. In each orientation the two worlds share at most f+g nonmissing discrepancies, independently of the other orientation, since the four per-world error budgets used by the two orientations are distinct. This is the [named two-world directional criterion](https://github.com/eliottcassidy2000/math/commit/7cc07e27be3ec1eb72abe24e55b8d7e76f48e78c). In contrast, selecting the next physical coordinate depends on which direction has been used so far. The minimax replay retains separate zero-to-one and one-to-zero counters in each world. Located erasure spends a coordinate but does not move a world to a more expensive error tier.

The row labelled 562 is the particular profile that attains eight reads against two arbitrary errors and one missing report; the 561 rows refer to actual stored profile size, not a count of flags. Source symbols >10000 name once-only reserves at the ten ordered variable sites, as in the original replay. There is no primality or global-storage claim.

```js
function fixed(W,F,f,g,e){
 const Q=[...new Set(W.flat())],m=1<<W.length,pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
 const T=[];
 for(let s=1;s<m;s++){let a=0;for(let i=0;i<W.length;i++)if(s>>i&1)a|=F[i];if(a===15&&!T.some(z=>(s&z)===z))T.push(s)}
 if(T.some(z=>pop(z)!==2))throw Error('not pairwise');
 const P=T.map(z=>W.filter((_,i)=>z>>i&1).map(L=>Q.reduce((a,x,i)=>a|(+L.includes(x)<<i),0)));
 let best=Infinity,S=null;
 for(let z=0;z<1<<Q.length;z++){
  if(pop(z)>=best)continue;
  if(P.every(([a,b])=>Math.max(0,pop(z&a&~b)-f-g)+Math.max(0,pop(z&b&~a)-f-g)>e)){
   best=pop(z);S=Q.filter((_,i)=>z>>i&1);}
 }
 return [isFinite(best)?best:null,S];
}
function adaptive(W,F,f,g,e){
 const all=(1<<W.length)-1,D=new Uint8Array(all+1);
 for(let k=1;k<=all;k++)D[k]=D[k&(k-1)]|F[31-Math.clz32(k&-k)];
 const G=new Map();
 for(const q of new Set(W.flat())){const m=W.reduce((a,S,i)=>a+(S.includes(q)?1<<i:0),0);if(m&&m!==all)G.set(m,(G.get(m)??0)+1);}
 const M=[...G.keys()],A=[...G.values()],R=[];let z=1;
 for(let a of A){R.push(z);z*=a+1;}
 const memo=new Map(),len=(f+1)*(g+1),K=A.reduce((a,b)=>a+b,0);
 function go(b,r,d,e){
  if(D[b.reduce((a,v)=>a|v,0)]!==15)return true;if(!d)return false;
  const k=b.join()+"/"+r+"/"+d+"/"+e;if(memo.has(k))return memo.get(k);
  for(let i=0;i<M.length;i++)if(Math.floor(r/R[i])%(A[i]+1)){
   let m=M[i],n=r-R[i],x=[],y=[];
   for(let a=0;a<=f;a++)for(let c=0;c<=g;c++){let j=a*(g+1)+c;
    x[j]=(b[j]&~m)|(c?b[j-1]&m:0);
    y[j]=(b[j]&m)|(a?b[j-g-1]&~m:0);
   }
   if((!e||go(b,n,d-1,e-1))&&go(x,n,d-1,e)&&go(y,n,d-1,e)){
    memo.set(k,true);return true;
   }
  }
  memo.set(k,false);return false;
 }
 for(let j=0;j<=K;j++)if(go([all,...Array(len-1).fill(0)],z-1,j,e))return j;
 return null;
}
const rows=[[0,[[3,11,31,10000],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],[7,3,5,14,12]],[5,[[3,5,11,10300],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],[13,3,5,14,12]],[7,[[3,5,11,10300],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],[13,5,14,12]]];
const want=[[0,0,2,0,4],[0,0,1,1,5],[0,0,0,2,6],[0,1,2,0,8],[0,1,1,1,10],[0,1,0,2,12],[0,2,2,0,null],[0,2,1,1,null],[0,2,0,2,null],[5,0,2,0,4],[5,0,1,1,5],[5,0,0,2,6],[5,1,2,0,8],[5,1,1,1,10],[5,1,0,2,12],[5,2,2,0,null],[5,2,1,1,null],[5,2,0,2,null],[7,0,2,0,3],[7,0,1,1,3],[7,0,0,2,3],[7,1,2,0,6],[7,1,1,1,6],[7,1,0,2,6],[7,2,2,0,null],[7,2,1,1,null],[7,2,0,2,null]];
const got=[];
for(const [j,W,F] of rows)for(const e of [0,1,2])for(const [f,g] of [[2,0],[1,1],[0,2]])
 got.push([j,e,f,g,adaptive(W,F,f,g,e)]);
if(JSON.stringify(got)!==JSON.stringify(want))throw Error("adaptive");
for(const [j,W,F] of rows){
 const a=[0,1,2].map(e=>fixed(W,F,2,0,e)[0]);
 if(String(a)!==(j===7?"3,7,":"6,13,"))throw Error("fixed");
}
```

The [missing-bucket distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/b5f92effd15060f2c68f728610a6b6224f9e27aa) motivates keeping erased reads separate. Lateral archives: [Golay winding support](https://github.com/eliottcassidy2000/math/commit/0261a7a9663855ec067d25aa6d6355fec3ed5a56), [signed Moore residuals](https://github.com/eliottcassidy2000/math/commit/a660dff53f81390941318acf5c545403d1529862), and [positive-face deck constraints](https://github.com/eliottcassidy2000/math/commit/06fe4482a3b66af2286dcfbce9a5352d72c50f84).
