# Exactly three full-weight rotation schedules realize the 24 late Rule 30 reads

The [late-phase incompatibility graph](rule30_nim_late_phase_incompatibility_matching_20261211.md) has a 24-phase compatible family, originally realized with 36 full-weight schedules. The [subsequent uniqueness certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796975901768419) shows that the 24-phase family is unique. Its optimal number of **full-weight rotation schedules is three**, or 765 rows. This means pairwise independence of the 24 reads on one fixed input board, not 24-way joint independence. Other models that allow field gains or nonrotational output maps are different.

In increasing order of times

    17 18 19 20 23 25 27 28 29 30 33 35 37 38 39 40 43 45 47 48 49 50 53 55

use the following left-rotation schedules:

    0 7 5 2 0 5 7 2 4 7 7 6 2 1 7 0 2 3 2 4 6 5 1 0
    0 5 0 0 4 4 4 2 3 3 1 3 2 5 5 5 7 5 5 6 6 6 0 6
    0 2 3 3 5 1 6 3 1 7 6 3 5 1 6 6 5 6 4 0 0 2 2 0

Install all 255 nonzero weights for each schedule, using independent starting rows and reusing every row across all times.

## Exact pair rule and obstruction

For each ordered pair of increasing times h,k and relative rotation r, let Bad_(h,k)(r) be the set of normalized input masks a with no zero Walsh factor under any nonzero weight, taking the output mask at time k to be 1. This is legitimate by simultaneous dual scalar multiplication across the full bank. A common spatial rotation on the two reads can be put into the uniformly random input by rotation equivariance of Rule 30. Thus a pair of schedules with relative rotations r,s succeeds exactly when Bad(r) and Bad(s) are disjoint; for three schedules require all three sets to have empty intersection. The case where the time-k mask is zero is tested separately by the individual marginal check, which is unchanged by rotation.

The displayed schedules pass all 276 pair checks. For the lower bound, only the eight times **38,39,40,45,48,49,50,55** are needed. In a hypothetical two-schedule solution, a time has a label in (Z/8)². For each time pair the allowable label differences are exactly those for which the two Bad sets are disjoint. Normalize the first time's two labels to zero, since translating all labels in one schedule leaves each pair difference unchanged. Search the eight-time system by repeatedly assigning the time with the fewest available labels among those compatible with the assignments already made. This exhausts the possibilities in 93 nodes, none complete. The certificate below recomputes all relevant Bad sets from the map and confirms this finite infeasibility, without relying on a heuristic search for the upper witness.

For an independent quick uniqueness check, in the original 16-edge matching all eight unmatched times must be retained in any size-24 choice. Their neighbors must be deleted, forcing the other endpoint of each affected matching edge to be retained. In three rounds the forced deletions are respectively {21,24,26,31,41,44,46,51,54}, {22,32,34,42,52}, and {16,36}. This gives the same unique family as the period-10 certificate.

## Replay

```js
const AH=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const PH=[
 [0,7,5,2,0,5,7,2,4,7,7,6,2,1,7,0,2,3,2,4,6,5,1,0],
 [0,5,0,0,4,4,4,2,3,3,1,3,2,5,5,5,7,5,5,6,6,6,0,6],
 [0,2,3,3,5,1,6,3,1,7,6,3,5,1,6,6,5,6,4,0,0,2,2,0]
];
const p=new Uint8Array(256);
for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let v=0;for(let i=0;i<8;i++)v|=p[mul(w,1<<i)&a]<<i;return v;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){
 x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
 return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;
}
const A=[];let f=Array.from({length:256},(_,x)=>x);
for(let h=0;h<=55;h++){
 const z=new Uint32Array(256*8);
 for(let a=0;a<256;a++)for(let x=0;x<256;x++)z[8*a+(x>>5)]|=p[a&f[x]]<<(x&31);
 A[h]=z;f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
const core=[38,39,40,45,48,49,50,55].map(h=>AH.indexOf(h));
const D=Array.from({length:8},()=>Array(8));
for(let i=0;i<AH.length;i++){
 const H=A[AH[i]];
 if(!Array.from({length:255},(_,j)=>T[j+1][1]).some(a=>
  H.slice(8*a,8*a+8).reduce((s,x)=>s+pop(x),0)===128))
  throw Error("marginal fails");
 for(let j=i+1;j<AH.length;j++){
  const K=A[AH[j]], need=new Set(PH.map(R=>(R[j]-R[i])&7));
  const u=core.indexOf(i),v=core.indexOf(j);
  if(u>=0&&v>=0)for(let r=0;r<8;r++)need.add(r);
  const B=Array(8);
  for(let r of need){
   let mask=0n;
   for(let a=0;a<256;a++){
    let ok=false;
    for(let w=1;w<256&&!ok;w++){
     const x=T[w][a]*8,y=rot(T[w][1],r)*8;
     let s=0;for(let t=0;t<8;t++)s+=pop(H[x+t]^K[y+t]);
     ok=s===128;
    }
    if(!ok)mask|=1n<<BigInt(a);
   }
   B[r]=mask;
  }
  if(PH.map(R=>B[(R[j]-R[i])&7]).reduce((m,b)=>m&b)!==0n)
   throw Error("three schedules fail");
  if(u>=0&&v>=0){
   D[u][v]=Array.from({length:64},(_,x)=>(B[x&7]&B[x>>3])===0n);
   D[v][u]=Array.from({length:64},(_,x)=>D[u][v][((-x)&7)|(((-(x>>3))&7)<<3)]);
  }
 }
}
const Q=new Int8Array(8).fill(-1);Q[0]=0;
let visits=0;
function diff(x,y){return ((y-x)&7)|((((y>>3)-(x>>3))&7)<<3);}
function search(d){
 visits++;if(d===8)return true;
 let u=-1,best=null;
 for(let j=0;j<8;j++)if(Q[j]<0){
  const c=[];for(let x=0;x<64;x++){
   let ok=true;for(let i=0;i<8;i++)if(Q[i]>=0&&!D[i][j][diff(Q[i],x)]){ok=false;break;}
   if(ok)c.push(x);
  }
  if(best===null||c.length<best.length){u=j;best=c;}
 }
 for(let x of best){Q[u]=x;if(search(d+1))return true;Q[u]=-1;}
 return false;
}
if(search(1)||visits!==93)throw Error("two-schedule obstruction mismatch");
```
