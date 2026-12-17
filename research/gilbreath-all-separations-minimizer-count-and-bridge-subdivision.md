# Shortest admissible first-drop pairs at all precisions, with all bridge choices

The [all-separation span theorem](https://github.com/eliottcassidy2000/math/blob/3fc78eade57431864e843be125b9abfdfbd02fcd/research/gilbreath-first-drop-minimum-span-over-all-physical-shifts.md) located the shortest span for s≥12. Its span reduction can merge a bridge, but that can lose distinct physical tapes. Here the physical minimizers are counted with the sites inside the bridge retained. Tape order is chronological, and translations of the entire tape do not count as different.

| s | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| minimum full span | 106 | 106 | 116 | 132 |
| minimum tapes, counting all bridge subdivisions | 6 | 6 | 3 | 1 |

For **every s≥5**, the minimum full span already follows the earlier formula 4q+2K_s with q=2^s. The number of minimum physical tapes in order of s mod 12 is
```
3,2,1,1,2,2,4,1,2,2,5,1.
```
The new distinction is at residue 0: two collapsed-bridge minimizers, but one admits an extra interior prime site at offset 2 in half-gap units, for three physical minimizers. At residue 2 its length-two half-gap bridge cannot be subdivided while remaining admissible. Thus no optimum reuses a gap within the two marked windows, but an optimum can have **two intermediate gaps**, despite a one-gap bridge always sufficing for minimum span. At s=1 or 2, the two orders of the same collapsed patterns have 4 and 2 possible bridge subdivisions (including no subdivision).

## Exact replay

For s≤4 the maximal-overlap upper bound 81 in half-span bounds the search. Enumerate the maximal-overlap form separately. With at most one shared gap, the other forms are (a,b,d+x,y,e) and (a,b,x,d+y,e) in either order, with positive x,y and positive d divisible by q. Earlier starts at distance 1 or 2 are ruled out by the positive-drop argument. There is no loss of possible spans in collapsing the bridge: admissibility survives deleting sites. Conversely every physical tape at the optimum is recovered by checking each possible set of inserted sites strictly inside that same bridge. It does not change either marked window or the span.

For s=5 through 11 check directly. At larger s the affine stabilization argument in the linked note applies; the replay substitutes q=4096 for comparison tests and restores q mod p for the sieve. The bridge lengths at the only two bridged large-precision optima are 5 and 2, hence a subdivided tape has at most sixteen sites. The additional sieve prime 13 has doubling period 12, so the period-60 arithmetic replay is still complete. These are locally admissible offset sets, not a proof that they occur as consecutive primes.

```js

function solve(q,cap,large,sExp){
 const v=x=>x===0?99:31-Math.clz32(x&-x);
 function tri(x){const A=[],B=[];while(x.length){A.push(x[0]);B.push(...x.map(v));x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));}return [A,B.join(),A.findIndex((z,i)=>i&&z<A[i-1])];}
 function valid(A,B){const [R,X,j]=tri(A),[S,Y,k]=tri(B);return X===Y&&j>=2&&k>=2&&j!==k&&R[j]&&S[k];}
 function pow(s,p){let x=1;while(s--)x=2*x%p;return x;}
 const seen=new Set(); let best=cap, opts=[];
 function add(A,B,h,g){
  const t=h===3?[...A,...B.slice(2)]:h===4?[...A,...B.slice(1)]:[...A,...(g?[g]:[]),...B];
  const w=t.reduce((a,b)=>a+b,0);
  if(w>best)return;
  const P=[0];for(const x of t)P.push(P.at(-1)+x);
  if([3,5,7,11].some(p=>P.length>=p&&new Set(P.map(x=>sExp===undefined?x%p:((Math.floor(x/q)*pow(sExp,p)+x%q)%p))).size===p))return;
  if(w<best){best=w;opts=[];seen.clear();}
  const k=h+":"+t.join();if(!seen.has(k)){seen.add(k);opts.push([h,t]);}
 }
 if(!large){
 for(let a=1;9*a+2<=cap;a++)for(let b=2*a;3*a+3*b+2<=cap;b++)for(let c=1;3*a+3*b+2*c<=cap;c++)for(let d=q*(1-Math.ceil(c/q));d<a;d+=q){
  if(!d)continue;
  const A=[a,b,c,a,b],B=[a,b,c+d,a-d,b];if(valid(A,B))add(A,B,3,0);
 }}else{
 for(let a=1;9*a+2<=57;a++)for(let b=2*a;3*a+3*b+2<=57;b++)for(let x=1;3*a+3*b+2*x<=57;x++){const A=[a,b,q+x,a,b],B=[a,b,x,a+q,b];if(valid(A,B))add(A,B,3,0);}
 }
 const bound=large?35:cap;
 for(let a=1;a<=bound;a++)for(let b=2*a;b<=bound;b++)
 for(let x=1;2*(a+b+x+2)-a<=bound;x++)for(let y=1;2*(a+b+x+y+1)-a<=bound;y++)
 for(let e=1;2*(a+b+x+y+e)-a<=bound;e++){
  for(let d=q;d+2*(a+b+x+y+e)-a<=cap;d+=q){
   if(2*d+2*(a+b+x+y+e)-a>best)break;
   const A=[a,b,d+x,y,e],B=[a,b,x,d+y,e];if(!valid(A,B))continue;
   for(const [X,Y] of [[A,B],[B,A]]){
    if(e===a)add(X,Y,4,0);add(X,Y,5,0);
    const w=2*d+2*(a+b+x+y+e);for(let g=1;w+g<=best;g++)add(X,Y,6,g);
   }
  }
 }
 return [best,opts];
}

const want=[[35,2,3],[26,2,2],[32,1,1],[26,1,1],[34,2,2],[26,2,2],[34,4,4],[26,1,1],[34,2,2],[26,2,2],[34,5,5],[26,1,1]];
const small=[[53,2,6],[53,2,6],[58,3,3],[66,1,1]];
function count(O,q,s){
 const pow=(s,p)=>{let x=1;while(s--)x=2*x%p;return x;};
 let n=0;
 for(const [h,T] of O){
  n++;if(h!==6)continue;
  if(T[5]>(s===undefined?7:5))throw Error("long bridge");
  const x=T.slice(0,5).reduce((a,b)=>a+b,0),P=[0];
  for(const z of T)P.push(P.at(-1)+z);
  for(let S=1;S<1<<(T[5]-1);S++){
   const D=P.slice();
   for(let j=1;j<T[5];j++)if(S>>(j-1)&1)D.push(x+j);
   if([3,5,7,11,13,17].every(p=>p>D.length||new Set(D.map(t=>s===undefined?t%p:(Math.floor(t/q)*pow(s,p)+t%q)%p)).size<p))n++;
  }
 }
 return n;
}
for(let s=1;s<12;s++){
 const q=2**s,[w,O]=solve(q,s<=4?81:2*q+35,s>=5),A=s<=4?small[s-1]:want[s%12];
 if([w-(s<=4?0:2*q),O.length,count(O,q)].join()!==A.join())throw Error("small "+s);
}
for(let s=0;s<60;s++){
 const q=4096,[w,O]=solve(q,2*q+35,true,s);
 if([w-2*q,O.length,count(O,q,s)].join()!==want[s%12].join())throw Error("period "+s);
}
```
