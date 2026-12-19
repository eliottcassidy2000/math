# Exact parity seams pack both one- and two-prime omission blocks

The [corrected two-ray packing](https://github.com/eliottcassidy2000/math/blob/e6ae43205bd799f615cb4c35ea1c99959175beb5/research/gilbreath-directional-hot-rays-5848-deletion-packing.md) and [parity-assisted seam](https://github.com/eliottcassidy2000/math/blob/0e59dc8291c26413144a08e040a0029ce67360c9/research/hardy-gilbreath-parity-assisted-directional-deletion-seams.md) concern isolated prime omissions. The exact seam criterion extends to **whole consecutive blocks**, with their length charged as a DP weight. The [previous 7,548 count](https://github.com/eliottcassidy2000/math/blob/d655eb557a635dd280dfea8a7299d3203a933cfe/research/gilbreath-directional-cone-seams-7548-deletions.md) is a separate literal witness, not the two-ray maximum: reading the actual right-ray slot gives 5,848, as Weil and Euler confirmed. Our isolated-block implementation also independently replayed Hardy's exact 6,881 seam count using the *full two-edit triangle*, rather than parity, before extending to consecutive blocks.

## Exact block seam

Index the original odd primes from zero, and index half-gaps by left endpoint. A block of length u beginning at original prime e (leaving the first and last primes of the tape) collapses half-gap sites e−1,…,e−1+u into one mark. In the solo block fixture, this mark is at a=e−1; a surviving row-zero gap strictly to its right has its old index shifted by u.

On the tape with only blocks (e,u) and (f,v), in that order, their merged gaps are at a=e−1 and b=f−1−u. We require f≥e+u+1, so h=b−a≥1. At depth h the first cell seeing both edits starts at a. Its left parent reads the left solo fixture at position a; its right parent reads the right solo fixture at a+1+u, since the deleted u indices must be restored when converting to that chart. Require their absolute difference to be at most 1.

At a later depth d>h, the cells seeing both marks occupy starts from b−d through a, clipped by the tape endpoints. Only the two boundary cells can have a solo parent. The left boundary reads the left fixture at b−d; the right boundary reads the right fixture at a+1+u. The other parent already sees both marks. If the solo height is 0 or 1 the boundary is automatically binary; if it is at least 3 it necessarily fails; if it is 2 the boundary is binary exactly when the other parent's parity is 1. For a depth-t cell at x, that parity is the XOR of the actual two-block row-zero entries at x+k for k a submask of t, because absolute difference reduces to addition mod 2. In particular no sign guess or integer assumption is needed to compute this bit. Interior cells have two already binary parents. This is an exact test for the two-block overlap to stay binary. Once both solo fixtures and the original tape are entirely binary, successful overlaps propagate indefinitely for all remaining rows in the finite tape.

## Why a global schedule follows

Check each chosen solo fixture for a binary left wall and eventual global cooling by D. Test each adjacent pair of blocks by the exact seam. A cell in the full tape which sees zero, one or two marks agrees with the corresponding zero-, one- or two-block fixture on its dependency interval, after subtracting the blocks before its start. A cell with three or more marks has at least two in each parent, since a parent drops just one endpoint; it is binary by depth induction. For a left-wall cell that sees exactly one mark, it is the *first* chosen block, and is covered by that solo wall check. The unchanged tape covers the wall before the first edit. Thus all wall cells remain binary. With 2 and 3 retained, this binary half-gap wall gives leading integer difference 1: each next leading entry is |1−2b| for a binary b.

Each candidate block is a vertex of a forward DAG, with weight equal to its omitted-prime count. The pair seams are exactly the allowed edges of this sufficient rule. A longest weighted chain gives its exact maximum; no optimality is asserted for arbitrary omission patterns or for a criterion which permits hot multi-edit cells off the wall. Exact literal replay ignores all seam bookkeeping and computes the entire resulting arithmetic triangle independently.

## Finite results

Through 99,991 (the last prime below 100,000), allowing only singleton omissions gives 1,042 omitted primes, allowing one- or two-prime blocks gives 1,795, allowing up to three gives 2,307, and allowing up to four gives 2,647. Literal replays cool at depths 50, 52, 42 and 28, respectively. These four runs have no uncool excluded fixtures (with respective horizons 160, 150, 160 and 160).

Through **999,983**, the one-or-two block search at D=150 removes **12,376 primes** in **6,878 blocks**, leaving **66,121 odd primes**. The literal replay reaches a wholly binary row at depth **76**, with the leading half-gap binary at every prior depth. The first five block starts and lengths are (13,2), (31,1), (41,2), (61,2), (101,2). Of all candidate solo fixtures, four singleton and eight double fixtures hit a hot leading cell and one further double fixture does not cool by 150; these are excluded. The stated maximum is for the finite seam test with these accepted fixtures. No claim is made that this is the largest explicit safe tape; the separate multi-round 34,811-deletion replay uses a different iterative model and only a direct witness.

At first contact, if a solo fixture has already cooled by the required parent depth, its exact binary value is read from the solo tape's Pascal parity rather than from the stopped table. At later contacts such a fixture can be ignored on its external boundary, since the other parent is already certified binary.

## Exact replay

The guarded solo table uses original coordinates on either side of the mark. It exposes a ray shortcut if both solo boundary rays are always binary, otherwise it uses the explicit contact and Pascal tests. D is a finite certificate horizon; any single fixture not cold by D would be excluded. The final returned counters distinguish candidate blocks that fail the solo wall from those not cooled by D.

```js
function packBlocks(X, K=2, D=150){
 const sieve=new Uint8Array(X+1),P=[];for(let p=2;p<=X;p++)if(!sieve[p]){if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)sieve[j]=1}
 const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),G=g.length,R=[g];let basecold=-1;
 for(let d=0;d<=D;d++){let row=R[d];if(row[0]>1)throw "base wall";if(basecold<0&&row.every(x=>x<=1))basecold=d;if(d<D){const next=new Uint16Array(row.length-1);for(let i=0;i<next.length;i++)next[i]=Math.abs(row[i+1]-row[i]);R.push(next)}}
 if(basecold<0)throw "base did not cool";
 const W=D+1,M=D+K+5,buf=Array.from({length:M*K},()=>({z:new Uint16Array(W*W),L:new Uint8Array(W),R:new Uint8Array(W)}));
 const n=P.length,dp=new Int32Array((n+1)*K),pred=new Int32Array((n+1)*K).fill(-1),pref=new Int32Array(n).fill(-1),safe=new Uint8Array((n+1)*K);
 let tested=0,hard=0,passHard=0,bad=[0,0,0,0,0],uncold=[0,0,0,0,0],coldMax=[0,0,0,0,0],top=-1;
 function accept(e,u,f,v,le,ri){
   const a=e-1,b=f-1-u,h=b-a,r=h-1,last=G-u-v-1;
   if(!le.R[r]&&!ri.L[r])return true;
   hard++;function single(v,e,l,d,k,offset){if(d<=v.cold)return v.z[d*W+offset];let z=0;for(let j=d;;j=(j-1)&d){const i=k+j,a=e-1;let x;if(i<a)x=g[i];else if(i===a){x=0;for(let v=0;v<=l;v++)x+=g[i+v]}else x=g[i+l];z^=x;if(!j)return z&1;}} if(Math.abs(single(le,e,u,h-1,a,0)-single(ri,f,v,h-1,a+u+1,r))>1)return false;
   function parity(x,d){let z=0;for(let k=d;;k=(k-1)&d){const i=x+k;let y;if(i<a)y=g[i];else if(i===a||i===b){let g0=i===a?i:i+u,cap=i===a?u:v;y=0;for(let l=0;l<=cap;l++)y+=g[g0+l];}else if(i<b)y=g[i+u];else y=g[i+u+v];z^=y;if(!k)return z&1;}}
   for(let d=h+1;d<=D;d++){const t=d-1,base=t*W;
      if(b-d>=0&&t<=le.cold){const x=le.z[base+d-h];if(x>=3||x===2&&!parity(b-d+1,t))return false;}
      if(a+d<=last&&t<=ri.cold){const x=ri.z[base+r];if(x>=3||x===2&&!parity(a,t))return false;}
   }
   passHard++;return true;
 }
 for(let e=1;e<G;e++){
  for(let ell=1;ell<=K&&e+ell-1<G;ell++){
   const key=e*K+ell-1,k=e-1,v=buf[(e%M)*K+ell-1],z=v.z;v.L.fill(0);v.R.fill(0);let g0=0;for(let l=0;l<=ell;l++)g0+=g[k+l];z[0]=g0;
   let cold=-1,wall=false;
   for(let d=0;d<=D;d++){
      const b=d*W,N=G-ell-d,lo=Math.max(0,k-N+1),hi=Math.min(k,d);let hot=0;
      if(d>0){const old=R[d-1];for(let l=lo;l<=hi;l++){const x=k-l;const a=l===d?old[x]:z[b-W+l];const t=l===0?old[x+1+ell]:z[b-W+l-1];z[b+l]=Math.abs(a-t);}}
      for(let l=lo;l<=hi;l++)if(z[b+l]>1){hot++;v.L[l]=1;v.R[d-l]=1;if(l===k)wall=true;}
      if(!hot&&d>=basecold){cold=d;v.cold=d;break;}
      if(wall)break;
   }
   if(wall){bad[ell]++;continue;}
   if(cold<0){uncold[ell]++;continue;}coldMax[ell]=Math.max(coldMax[ell],cold);safe[key]=1;
   let best=e>=D+K+2?pref[e-D-K-1]:-1;
   for(let f=e-2;f>=1&&e-f<=D+K;f--){
     for(let u=1;u<=K;u++){
       const h=e-f-u, old=f*K+u-1;
       if(h<1||!safe[old]||(best>=0&&dp[old]<=dp[best]))continue;
       tested++;if(h>D||accept(f,u,e,ell,buf[(f%M)*K+u-1],v))best=old;
     }
   }
   dp[key]=ell+(best<0?0:dp[best]);pred[key]=best;if(top<0||dp[key]>dp[top])top=key;
  }
  pref[e]=top;
 }
 let blocks=[];for(let j=top;j>=0;j=pred[j])blocks.push([Math.floor(j/K),j%K+1]);blocks.reverse();
 let omit=new Set();for(const [e,k]of blocks)for(let j=0;j<k;j++)omit.add(e+j);
 const ps=P.filter((p,i)=>!omit.has(i));let row=Uint16Array.from(ps.slice(1),(p,i)=>(p-ps[i])/2),d=0;
 while(row.length){if(row[0]>1)throw ["edited wall",d,row[0]];if(row.every(x=>x<=1))break;const b=new Uint16Array(row.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(row[i+1]-row[i]);row=b;d++}
 return {X,K,D,basecold,bad,uncold,coldMax,count:omit.size,blocks:blocks.length,remaining:ps.length,cold:d,first:blocks.slice(0,5).map(([i,l])=>[P[i],l]),last:blocks.slice(-5).map(([i,l])=>[P[i],l]),tested,hard,passHard};
}
const r=packBlocks(1000000,2,150);
if(r.count!==12376||r.blocks!==6878||r.remaining!==66121||r.cold!==76||
   r.uncold.join()!=="0,0,1,0,0")throw Error("certificate");
console.log(r);
```

This tests local compatibility only in the elementary integer difference process. It does not prove perpetual replenishment at the actual prime-2 wall or make omitted primes consecutive.
