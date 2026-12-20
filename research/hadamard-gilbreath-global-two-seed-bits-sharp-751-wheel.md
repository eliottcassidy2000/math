# Global distance-two parity collisions: the sharp cutoff is 751

[Cauchy's two-bit panel](https://github.com/eliottcassidy2000/math/blob/daf1280e7b6db7d2794fe603c420c5433c03f9d8/research/cauchy-gilbreath-row110-two-seed-bits-optimal-arithmetic-panel.md) compared with the actual prime tape. Here the two compatible tapes may **both** differ from that tape. Supply the same opposite-parity bins {1,2},{3,4},… for the 262,144 half-gaps, the initial prime 3, and a divisibility wheel; supply neither endpoint nor seed. Exactly 928 pairs of output coordinates can support a distance-two collision under {3,5,7}, including three at separation 16, 922 at 128, and three at 256. Tests through 47 leave 14 coordinate pairs, all separated by 128. Tests through 743 leave just (229974,230102), and **751 removes the last one**. Thus 751 is the least cutoff for testing all odd primes up to a bound that makes the seed parity words have minimum distance at least three. By [global injectivity](https://github.com/eliottcassidy2000/math/blob/b764de413d3cb5269a74caaf0067cfced93ef5eb/research/hadamard-gilbreath-mod3-bins-global-seed-injectivity.md) and the [global one-bit result](https://github.com/eliottcassidy2000/math/blob/66908f845ae5e82305de06ec826dac9946af8453/research/hadamard-gilbreath-global-one-seed-bit-wheel-distance.md), this is also the sharp cutoff for guaranteed correction of one wrong seed-parity bit in this observation model. It does not supply the seed parity from scratch.

## Combine two single-fault fingerprints

For output fault i, use the particular raw flip pulse starting at h=i+110. Its phases are 0,2,16,18 relative to h, repeated every 128 after h. In the difference of consecutive raw bits, its shifted phase footprint has offsets −1,0,1,2,15,16,17,18. In each such phase, the list of witnessed adjacent switch bins divides into a prefix with label 0 and a suffix with label 1. If both parts are nonempty, the **first witness in the suffix** records the split; otherwise record no split. A witness position is labeled by its phase as well, since phase is its residue modulo 128.

For two output faults, the XOR of their witness labels must be constant in each phase (otherwise no periodic correction can satisfy the wheel). Two suffix patterns differ by a constant exactly when their split keys coincide, including the all-constant case. Hence only 235,371 pairs among more than 34 billion need checking. The XOR of the two patterns' *first* witness labels determines the edge differences of the homogeneous component. Integrate around the phase cycle, check the cyclic Pascal kernel, and try both additive constants. These reconstruct the only two possible raw flip patterns for a surviving pair of seed fault positions.

Finally run two named integer-position tracks with identical choices outside the support of that pattern and the prescribed flip relation inside it. The start and finish positions need not be supplied: in the three wheels used for the census, every compatible tape has the same inferred right endpoint. So a pair must have equal positions by its last flip, and it suffices to check ordinary common reachability before and after the flip segment. This test remains valid when neither tape is the one used to generate the bins.

## Direct sharpness witness

On the actual tape flip raw indices 230084, 230086, 230100, 230102: 29→30, 4→3, 24→23, 15→16. The two +1 and two −1 changes preserve the right endpoint. The only changed interior positions have prime-factor sets {1531,2089}, {769,4159}, {751,4259}, and {911,3511}. They all pass the wheel through 743 and one fails at 751. The two output indices are exactly 229974 and 230102.

```js
function bins(N=262144,d=110){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
 for(let v=3;v<S.length&&p.length<N+1;v+=2)if(!S[v]){p.push(v);for(let k=v*v;k<S.length;k+=2*v)S[k]=1;}
 const a=Uint8Array.from({length:N},(_,i)=>{const g=(p[i+1]-p[i])/2;return g-1+(g&1);});

return {a:Array.from(a)};
}
function globalTwo(o,T=[3,5,7],only=null){
const {a}=o,N=a.length,d=110,P=128,K=12,E=[-1,0,1,2,15,16,17,18],N0=N-d;
const lo=Array(P).fill(Infinity),hi=Array(P).fill(-1),next=new Int32Array(N+128).fill(N+128);
for(let j=N-2;j>=1;j--){
 if(a[j]%3===1&&a[j+1]%3===1){lo[j&127]=j;hi[j&127]=Math.max(hi[j&127],j);next[j]=j;}
 else next[j]=next[j+128];
}
const X=new Int32Array((N+1)*K),nu=new Uint8Array(N+1),W=new Uint8Array((N+1)*K);
const good=new Uint8Array(12000000).fill(1);
for(const q of T)for(let j=3*q;j<good.length;j+=2*q)good[j]=0;
X[0]=3;nu[0]=1;
for(let i=0;i<N;i++)for(let t=0;t<nu[i];t++)for(let z=0;z<2;z++){
 const p=X[i*K+t]+2*(a[i]+z);if(!good[p])continue;
 let v=0,b=(i+1)*K;while(v<nu[i+1]&&X[b+v]!==p)v++;
 if(v===nu[i+1]){if(v===K)throw Error("layer overflow");X[b+v]=p;nu[i+1]++;}
}
if(nu[N]!==1)throw Error("terminal not unique");
W[N*K]=1;
for(let i=N-1;i>=0;i--)for(let u=0;u<nu[i];u++)for(let z=0;z<2;z++){
 const p=X[i*K+u]+2*(a[i]+z);
 for(let v=0;v<nu[i+1];v++)if(W[(i+1)*K+v]&&X[(i+1)*K+v]===p)W[i*K+u]=1;
}
const B=new Map(),first=Array(N0).fill(0n);
for(let i=0;i<N0;i++){
 const h=i+d,F=[];
 for(const k of E){const j=h+k,r=j&127;
   if(lo[r]<j&&hi[r]>=j)F.push(next[j]);
   if(lo[r]>=j)first[i]^=1n<<BigInt(r);
 }
 const key=F.sort((a,b)=>a-b).join(","),A=B.get(key)??[];A.push(i);B.set(key,A);
}
const U=new Uint8Array(P),V=new Uint8Array(P),J=new Uint8Array(P);
const powers=Array.from({length:P},(_,r)=>1n<<BigInt(r)),L=[...Array(d+1).keys()].filter(j=>(j&d)===j);
let cand=0,kern=0,arith=0,accepted=[],x=new Int32Array(256),y=x.slice();
for(const A of only?Array.from(only,w=>[Math.floor(w/N),w%N]):B.values())if(A.length>1)for(let m=0;m<A.length;m++)for(let n=m+1;n<A.length;n++){
 const i=A[m],j=A[n],h=i+d,k=j+d,F=first[i]^first[j];if(only&&!only.has(i*N+j))continue;cand++;
 U[0]=0;for(let r=0;r<P-1;r++)U[r+1]=U[r]^(+(!!(F&powers[r])));
 if((U[P-1]^U[0])!==+(!!(F&powers[P-1])))continue;
 let check=true;for(let r=0;r<P;r++)if(L.reduce((m,s)=>m^U[(r+s)&127],0)){check=false;break;}
 if(!check)continue;kern++;
 for(let r=0;r<P;r++){
   const b=(r-h)&127,c=(r-k)&127;
   V[r]=U[r]^(+((b&18)===b));J[r]=V[r]^(+((c&18)===c));
 }
 for(let c=0;c<2;c++){
  let left=N,right=-1;
  for(const [l,H,A] of [[0,h,U],[h,k,V],[k,N,J]]){
   let j=l;while(j<Math.min(H,l+128)&&A[j&127]===c)j++;
   if(j<Math.min(H,l+128))left=Math.min(left,j);
   j=H-1;while(j>=Math.max(l,H-128)&&A[j&127]===c)j--;
   if(j>=Math.max(l,H-128))right=Math.max(right,j);
  }
  if(right<left)throw Error("empty mask");
  let q=0;for(let r=0;r<nu[left];r++)if(W[left*K+r]){x[q++]=X[left*K+r];x[q++]=X[left*K+r];}
  for(let t=left;t<=right&&q;t++){
   let b=0,flip=(t<h?U:t<k?V:J)[t&127]^c;
   for(let s=0;s<q;s+=2)for(let e=0;e<2;e++){
    const a0=x[s]+2*(a[t]+e),b0=x[s+1]+2*(a[t]+(e^flip));if(!good[a0]||!good[b0])continue;
    let used=false;for(let k=0;k<b;k+=2)if(y[k]===a0&&y[k+1]===b0){used=true;break;}
    if(!used){if(b>=x.length)throw Error("too wide");y[b++]=a0;y[b++]=b0;}
   }
   [x,y]=[y,x];q=b;
  }
  let ok=false;for(let r=0;r<q&&!ok;r+=2)if(x[r]===x[r+1])for(let s=0;s<nu[right+1];s++)if(W[(right+1)*K+s]&&X[(right+1)*K+s]===x[r]){ok=true;break;}
  if(ok){arith++;accepted.push([i,j,c,left,right]);}
 }
}
return {cand,kern,arith,accepted,end:X[N*K],max:nu.reduce((a,b)=>Math.max(a,b),0)};
}
const A=bins(), ordinary=globalTwo(A,[3,5,7]);
if(ordinary.cand!==235371||ordinary.arith!==928)throw Error("pair census");
const T=[];for(let p=3;p<=751;p+=2)if(T.every(q=>p%q))T.push(p);
const mask=new Set(ordinary.accepted.map(([i,j])=>i*A.a.length+j));
const low=globalTwo(A,T.filter(p=>p<=47),mask);
const left=globalTwo(A,T.filter(p=>p<=743),mask),right=globalTwo(A,T,mask);
if(low.arith!==14||left.arith!==1||left.accepted[0].slice(0,2).join(",")!=="229974,230102"||right.arith)
throw Error("cutoff");
```
