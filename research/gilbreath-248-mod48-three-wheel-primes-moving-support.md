# Three wheel primes retain the mod-48 raw guard certificate

Keep the [mod-48 five-anchor chart](https://github.com/eliottcassidy2000/math/blob/f6d48bb71dd2156f14eed4d0260fca1278e5bb56/research/gilbreath_248_guard_mod48_two_rows_same_guard.md): source offsets −235 through +120 about the actual prime 191,913,031, with exact labels at −235,−182,−1,0,+120 and the ordered residues modulo 48. [Euler dropped 17](https://github.com/eliottcassidy2000/math/blob/17d4d014ad3e000fbeb2da275433d8f22066909d/research/gilbreath-248-mod48-wheel13-and-one-local43.md); we can drop **11 as well**. Excluding multiples of **5, 7 and 13** alone leaves **7,239,456** increasing integer lifts and the same two depth-172 rows. All pass the entire in-strip baseline and 143 positive-depth guard checks, and the seven named ceilings are unchanged. Modulo 3 the residues are already prescribed by modulo 48.

## Factorization and exact moving separation

The anchors split the lift choices into head, left and right segments, with the original 248 gap between the central anchors. In each segment, start from the smallest positive steps compatible with the residue sequence. Every allowed increasing lift has exactly one representation as that staircase plus 48 times a nondecreasing integer sequence. The fixed terminal span gives its upper endpoint. A suffix DP skips impossible sequences.

| Perturbed segment | Admissible choices | Full reset to reference | Depth-172 rows |
|---|---:|---:|---:|
| Head | 28 | by depth 28 | 1 |
| Left | 14,364 | not uniformly by depth 172 | 2 |
| Right | 18 | by depth 63 | 1 |

For each sector and fold depth, record the minimum and maximum index of a difference from the actual-prime reference over all allowed sector alternatives. The moving supports of consecutive sectors remain separated by at least one unchanged entry whenever both are nonempty. Thus no comparison reads changes from two different sectors. Induction on depth identifies the combined result with the individual sector changes to the common reference, until the sectors reset. At depth 62, for example, left and right support extrema in start-index coordinates are 202 and 247, even though the right can need one more fold to reset. A crude initial support distance of 62 is not enough on its own to justify this last step.

The product is 28·14,364·18 = 7,239,456. The independent exact fold verifies the same two-row count and all the guard and magnitude checks, without enumerating that product. The seven ceilings (+11,+43,+96,+97,+104,+106,+107) are (56,24,6,6,8,6,6), attained by the reference. No alternate lift is claimed to be consecutive primes.

## Two indispensable primes in this chart

Even restoring every other original exclusion, omitting **7** allows raw label +10 to shift by +48 and produces depth-172 height 8 at +66. Omitting **13** admits shifts of −48 at +19 through +23 and +104,+105, and +48 at +32, producing height 12 at the same address. These are exact baseline failures in the original guard. This proves necessity of 7 and 13 among the original exclusions. It does **not** assert that omitting 5 is impossible.

## Replay

```js
function check(P,k){
 const A=P.slice(k-235,k+121), W=[5,7,11,13,17], N=A.length, ref=[A];
 const f=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 for(let d=1;d<=172;d++)ref.push(f(ref.at(-1)));
 function lift(a,b,mask){
  const T=A.slice(a,b+1),n=T.length-1,r=[T[0]], out=[];
  for(let i=1;i<=n;i++)r.push(r.at(-1)+1+(T[i]-T[i-1]-1)%48);
  const K=(T[n]-r[n])/48, can=Array.from({length:n+1},()=>Array(K+1).fill(false));
  can[n][K]=true;for(let i=n-1;i>=0;i--)for(let j=K,h=false;j>=0;j--){
   h=h||can[i+1][j];can[i][j]=h&&W.every((q,k)=>!(mask>>k&1)||(r[i]+48*j)%q!==0);
  }
  const S=[T[0]];function go(i,j){if(i>n){out.push(S.slice());return;}for(let z=j;z<=K;z++)if(can[i][z]){S.push(r[i]+48*z);go(i+1,z);S.pop();}}
  go(1,0);return out;
 }
 const G=j=>0<=j&&j<=65?63:96<=j&&j<=97?3:104<=j&&j<=108?4:0;
 const marks=[11,43,96,97,104,106,107], cap=[56,24,6,6,8,6,6];
 const same=(a,b)=>a.every((x,i)=>x===b[i]);
 function pass(x){
  if(marks.some((v,i)=>x[v+63]>cap[i]))return ["mark",...marks.map(v=>x[v+63])];
  for(let d=0;d<=63;d++,x=f(x))for(let j=-63+d;j<=120;j++)
    if(d>=G(j)&&d<=Math.max(G(j),G(j-1))&&x[j+63-d]>4)return [j,172+d,x[j+63-d]];
  return null;
 }

 const B=[[0,53],[53,234],[235,355]],stats=[],M=[];
 for(let s=0;s<3;s++){
  const [a,b]=B[s], L=lift(a,b,11), min=Array(173).fill(Infinity), max=Array(173).fill(-Infinity);
  let reset=0,rows=new Set(),nBad=0,veto=null;
  for(const v of L){
   const x=Int32Array.from(A);x.set(v,a);let d=0;
   for(;d<=172;d++){
    let lo=N-d,hi=-1;const rr=ref[d];for(let i=0;i<N-d;i++)if(x[i]!==rr[i]){lo=Math.min(lo,i);hi=i;}
    if(hi<0)break;min[d]=Math.min(min[d],lo);max[d]=Math.max(max[d],hi);
    if(d<172)for(let i=0;i<N-d-1;i++)x[i]=Math.abs(x[i+1]-x[i]);
   }
   reset=Math.max(reset,d);
   const Y=d<=172?ref[172]:Array.from(x.slice(0,N-172));
   rows.add(Y.join());const z=pass(Y);
   if(z){nBad++;veto??={z,dif:v.flatMap((w,i)=>w!==A[a+i]?[[a+i-235,w-A[a+i]]]:[])};}
  }
  M.push({min,max,reset});
  stats.push({s,c:L.length,reset,rows:rows.size,nBad,veto});
 }
 const meets=[];for(let i=0;i<2;i++)for(let d=0;d<172;d++)if(M[i].max[d]+1>=M[i+1].min[d])meets.push([i,d,M[i].max[d],M[i+1].min[d]]);
 return {stats,meets,edge:[M[1].max[62],M[2].min[62]]};
}
const P0=191913031,L=P0-11000,R=P0+9000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]), k=P.indexOf(P0);
const A=P.slice(k-235,k+121);
if([A[0],A[53],A[234],A[235],A.at(-1)].join()!=="191908421,191909489,191912783,191913031,191914963")throw Error("anchors");
const r=check(P,k);
if(r.meets.length||JSON.stringify(r.stats.map(({c,rows,nBad,reset})=>[c,rows,nBad,reset]))!=="[[28,1,0,28],[14364,2,0,173],[18,1,0,63]]")throw Error(JSON.stringify(r));
for(const [omit,delta,H] of [
 [7,[[10,48]],8],
 [13,[[19,-48],[20,-48],[21,-48],[22,-48],[23,-48],[32,48],[104,-48],[105,-48]],12]
]){
 const B=A.slice();for(const [i,j] of delta)B[i+235]+=j;
 if(B.some((v,i)=>[5,7,11,13,17].some(p=>p!==omit&&v%p===0)||(i>0&&v<=B[i-1])))throw Error("wheel witness");
 let x=B;for(let d=0;d<172;d++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 if(x[66+63]!==H)throw Error("failure site");
}```
