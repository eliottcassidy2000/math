# The shortest universal wheel reset is 2√D + O(log D)

The [shared-block binary square reset](https://github.com/eliottcassidy2000/math/blob/db96aa697c6bf1c1ca30a1c8b1c5db945f40e227/research/gilbreath-wheel-shared-block-binary-square-reset.md) can attain the leading constant in the [centered lower bound](https://github.com/eliottcassidy2000/math/blob/f552b8238d01432275d2d2edaa0129710583d393/research/gilbreath-wheel-shortest-reset-and-edit-tradeoff.md). For every odd D, all entrance phases and endpoints admit a deterministic reset of length **2√D+O(log D)**. Thus the optimal uniform length divided by √D tends to 2. The additive gap is not settled.

The only modification is to reserve **two copies of the next smaller square-sum trade instead of the largest trade**. Set both copies to the same bit; their changes add to the original largest weight. If k=ceil(log₂D), all actually placed trades now have binary exponents i≤k−2. Their unshifted spans are at most (5/2)√(2^(k−2)) ≤(5/(2√2))√D. With the O(log D) shift budget needed to avoid the finitely many reserved positions, they fit strictly inside the 2√D-scale interval for large D. Keeping the corrections in one common interval is essential: adding two separate interval lengths would not give the sharp constant.

As in the shared-block proof, reserve at most 4k+6 sites for the trades and a clean interval of O(√log D) sites as the filler for the consecutive-sums argument. Its existence threshold O((log D)^(3/2)) is eventually below 2√D. After removing the reserves and filler, an interval of length 2√D+O(log D) still has enough free positions to cover the whole first-coordinate residue space with fixed-cardinality subsets. Choosing the binary square corrections afterwards does not move the first endpoint. Both choices respect the original entrance phase, and the lower bound already applies at one centered phase.

The explicit replay uses 285 steps at D=10005 and 2110 at D=1000001; the unsplit construction can be shorter at these finite D, so one can take the better of the two. The split is what improves the guaranteed asymptotic constant. This concerns only endpoint reachability on the wheel; intermediate labels may be composite.

```js
const md=(a,D)=>(a%D+D)%D;
function layout(D){
 const k=Math.ceil(Math.log2(D)),tr=[[[0,4,6],[1,2,7]]],busy=new Set(tr[0].flat());
 const ids=[0],spec=k<3?Array.from({length:k-1},(_,i)=>[i+1,i+1]):[...Array.from({length:k-2},(_,i)=>[i+1,i+1]),[k-1,k-2],[k-1,k-2]];
 for(const [id,i] of spec){const s=2**(Math.floor(i/2)-(i%2===0?1:0)),t=2**i/s;let z=0;
  while([z,z+s,z+t,z+s+t].some(a=>busy.has(a)))z++;
  if(z>16*ids.length+8)throw Error("packing");
  tr.push([[z+s,z+t],[z,z+s+t]]);ids.push(id);for(const a of tr.at(-1).flat())busy.add(a);
 }
 const t=busy.size,g=2*Math.ceil(Math.sqrt(t+5))+4,m0=Math.ceil(2*Math.sqrt(D-1));
 let L=Math.max(Math.max(...busy)+1,m0+t+g),start=-1;
 for(;start<0;L++){
  let run=0;
  for(let i=0;i<L;i++){run=busy.has(i)?0:run+1;if(run===g){start=i+1-g;break;}}
 }
 L--;
 if(L>Math.max(Math.max(...busy)+1,m0+t+g,t+(t+1)*(g-1)+1))throw Error("length");
 const U=Array.from({length:L},(_,i)=>i).filter(i=>!busy.has(i)&&(i<start||i>=start+g));
 return {L,tr,g,start,U,ids};
}
function reset(D,P,s,a,b){
 const {tr,start,g,U,ids}=P,k=U.length>>1,h=g>>1,idx=Array.from({length:k},(_,i)=>i);
 const base=tr.flatMap(z=>z[0]), T0=base.reduce((r,x)=>r+x+1+s,0);
 const F0=h*(start+1+s)+h*(h-1)/2;
 let sum=idx.reduce((r,i)=>r+U[i]+1+s,0);
 const target=sum+md(a-T0-F0-sum,D);
 let delta=target-sum;
 while(delta>h*(g-h)){
  let i=k-1;while(i>=0&&idx[i]===(i===k-1?U.length-1:idx[i+1]-1))i--;
  if(i<0)throw Error("path");
  let step=U[idx[i]+1]-U[idx[i]];idx[i]++;delta-=step;
 }
 if(delta<0)throw Error("gap");
 const F=Array.from({length:h},(_,i)=>start+i);
 for(let i=h-1;i>=0;i--){const t=Math.min(delta,g-h);F[i]+=t;delta-=t;}
 const A=idx.map(i=>U[i]).concat(F),S=A.concat(base).reduce((r,x)=>r+(x+1+s)**2,0);
 const bits=md((b-S)*((D+1)/2),D);
 const Z=A.concat(tr.flatMap((t,i)=>t[Math.floor(bits/2**ids[i])%2]));
 if(new Set(Z).size!==Z.length||md(Z.reduce((r,x)=>r+x+1+s,0)-a,D)||md(Z.reduce((r,x)=>r+(x+1+s)**2,0)-b,D))throw Error("target");
}
let tests=0;
for(const D of [3,5,7,9,11,17,25,31]){const P=layout(D);for(let s=0;s<D;s++)for(let a=0;a<D;a++)for(let b=0;b<D;b++){reset(D,P,s,a,b);tests++;}}
console.log({tests,L:[101,10005,1000001].map(D=>[D,layout(D).L])});
```
