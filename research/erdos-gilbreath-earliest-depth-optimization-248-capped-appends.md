# Earliest-depth dynamic programming for anchored batch renewals

**PROVED for the fixed-cap pulse certificate scheme.** The [191-append certificate](https://github.com/eliottcassidy2000/math/blob/6701e39081eb720d2c4615b007b9a48171f8c4ef/research/riemann-gilbreath-multistage-parity-reserve-191-appends.md) keeps the original parity tape across renewals. There is an exact dynamic program for the best deterministic schedule within this scheme. The state for each total batch count k is just the *earliest uniformly certified binary depth* of the newest edge, not an aggregate pulse count and not a choice of specific prior half-gaps.

Let the old edge B have length n and a binary suffix beginning at D. A state (k,t) certifies every earlier apex and a binary suffix of the kth new edge from depth t onward, for all half-gaps in [1,H]. Write A_l=2^floor(log₂ l)(H−2)+(l−1)(l+2)/2 for the [shared cooling price](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md). The transition to k+l chooses the first depth T at which the worst-case number of pulses in [t,T) of the kth edge strictly exceeds A_l. Necessarily T≤n+k. The desired next l appends then cool by T and their apices are certified in order by binary staircase closure.

## Why earliest depth dominates

For t≤n the kth edge on [t,n+k) is precisely a zero-seed solution of the kth binary difference relation with B[t:n] plus any of the homogeneous k-bit initial states. The relation follows from binary closure across the earlier edges, and every k-bit initial state is reachable, since the update of all append parities at a fixed depth is unit triangular and the map to the newest edge's first k tail bits is a triangular Pascal read. The representative appends 1 and 2 are sufficient for this surjectivity. In particular the minimum for each prefix is exact.

If two schedules reach k at t₁≤t₂, restrict any output of the earlier certificate on [t₁,T) to [t₂,T). It is among the legal trajectories considered by the later certificate. The earlier minimum pulse count is therefore at least the later minimum. Consequently every transition from the later state can also be made no later from the earlier state. Keep just the least t per k and consider all l in increasing total order. To finish a certificate T may exceed n, but there is then no old tape left for another guaranteed recharge: any tail state is free, so its worst-case pulse count is zero. For H>4 there are finitely many reachable states, since each transition spends at least (H−2)l/2 depth positions, while the last depth is at most n+k. In particular k≤(n−D)/((H−2)/2−1).

## Prefix reserve without re-decoding the whole tape

The folded-period minimum itself uses the [halves-or-XOR min-plus rule](https://github.com/eliottcassidy2000/abstract-structures/blob/45029df2b68d88129234201d866407a0dd70194f/abstract-concepts/gilbreath-nondyadic-ordered-pulse-reserve-min-plus.md). For period M the homogeneous code is the ideal of (1+z)^(M−k) modulo z^M−1. If k≤M/2 the two halves coincide and their combined word is in the shorter k-code. Otherwise their XOR lies in the shorter (k−M/2)-code, and at each pair the cheaper assignment of the prescribed XOR can be taken independently. Hence only one recursive minimization is needed, at half the length.

Build the zero-seed particular solution by inverting each factor 1+z^(2^j) for each binary digit j of k: one increasing-position cumulative XOR with that lag performs each inverse, in O(n popcount(k)). The M residue lanes store cumulative numbers of particular ones. Each prefix query then reads O(M) entries, and each folded min-plus call costs O(M). Binary search locates each first admissible depth. This is the [named parity address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) retained across stages, not a probabilistic independence assumption.

## Sharp optimum of the certificate scheme at 299,903

At cap H=64 the reachable schedules give **248** capped appends after the true consecutive-prime prefix through 299,903, compared with 191 from published explicit schedules. A witnessing list starts **7,15,15,1** and follows with fourteen batches of 15. The first four batches cool at depths 567,1870,3206,3388 respectively; the final one cools at depth 26,126. For 15 appends the cooling price is 615 and the exact first reserve is 616. This result checks every intermediate apex for every sequence of positive half-gaps at most 64. The exact optimality refers only to deterministic schedules using this particular cooling inequality and the exact worst prefix reserve; it is not a sharp upper bound on actual safety. It does not show unbounded prime-gap control or indefinite replenishment.

The replay also checks the prefix oracle against exhaustive initial states on 48,384 small binary queries. Run in Node.js.

```js
function tape(X){
 const s=new Uint8Array(X+1),P=[];
 for(let i=2;i<=X;i++)if(!s[i]){if(i>2)P.push(i);for(let j=i*i;j<=X;j+=i)s[j]=1;}
 const B=new Uint16Array(P.length-1);let D=0,W=0;
 for(let n=0;n<B.length;n++){
  D=0;W=0;let h=(P[n+1]-P[n])/2;
  for(let i=0;i<=n;i++){const q=B[i];B[i]=h;h=Math.abs(h-q);if(B[i]>1){D=i+1;W=0;}else W+=B[i];}
 }
 return {P:P.at(-1),B,D,W};
}
function upper(W,H){let m=0;while(price(m+1,H)<W)m++;return m;}
function price(k,H){return 2**Math.floor(Math.log2(k))*(H-2)+(k-1)*(k+2)/2;}
function decode(C,k){
 const M=C.length;if(k===0)return C.reduce((s,w)=>s+w[0],0);
 if(k===M)return C.reduce((s,w)=>s+Math.min(...w),0);
 const h=M/2,Z=[];
 for(let i=0;i<h;i++){const [a,b]=C[i],[c,d]=C[i+h];
  Z.push(k<=h?[a+c,b+d]:[Math.min(a+c,b+d),Math.min(a+d,b+c)]);
 }
 return decode(Z,k<=h?k:k-h);
}
function prefixOracle(B,t,k){
 if(t>B.length)return L=>0;
 let M=1;while(M<k)M*=2;
 const n=B.length-t,f=Uint8Array.from(B.subarray(t));
 for(let d=1;d<=k;d*=2)if(k&d)for(let i=d;i<n;i++)f[i]^=f[i-d];
 const sum=Array.from({length:M},()=>[0]);
 for(let i=0;i<n+k;i++){const a=sum[i%M];a.push(a.at(-1)+(i<k?0:f[i-k]));}
 return L=>{
  if(k===0)return sum[0][L];
  const C=[];
  for(let i=0;i<M;i++){
   const m=L<=i?0:1+Math.floor((L-i-1)/M),w=sum[i][m];
   C.push([w,m-w]);
  }
  return decode(C,k);
 };
}
function schedule(B,D,H){
 const n=B.length, cap=Math.floor((n-D)/((H-2)/2-1));
 const E=Array(cap+1).fill(Infinity),parent=E.slice(),bill=E.slice();E[0]=D;
 let best=0,states=0;
 for(let k=0;k<=cap;k++)if(E[k]<Infinity){
  best=k;const t=E[k];if(t>n)continue;states++;
  const Q=prefixOracle(B,t,k),N=n+k-t;
  const full=Q(N);let previous=0;
  for(let l=1;k+l<=cap&&price(l,H)<full;l++){
   let a=previous,b=N,p=price(l,H);
   while(b-a>1){const c=(a+b)>>1;if(Q(c)>p)b=c;else a=c;}
   previous=b-1;
   const d=t+b;if(d<E[k+l]){E[k+l]=d;parent[k+l]=k;bill[k+l]=Q(b);}
  }
 }
 const path=[];for(let k=best;k;k=parent[k])path.unshift([k-parent[k],k,E[k],bill[k]]);
 return {best,cap,states,path};
}
let checks=0;for(let mask=0;mask<128;mask++){const B=Uint8Array.from({length:7},(_,i)=>(mask>>i)&1);for(let k=0;k<=8;k++)for(let t=0;t<=3;t++){const Q=prefixOracle(B,t,k);for(let L=0;L<=B.length-t+k;L++){
 let best=Infinity;
 for(let z=0;z<(1<<k);z++){const y=Array.from({length:k},(_,j)=>(z>>j)&1);for(let i=t;i<B.length;i++){let x=B[i];for(let j=0;j<k;j++)if((j&k)===j)x^=y[i-t+j];y.push(x);}
 best=Math.min(best,y.slice(0,L).reduce((x,z)=>x+z,0));}
 if(Q(L)!==best)throw Error("oracle");checks++;
}}}console.log(checks);
const {P,B,D,W}=tape(299903),R=schedule(B,D,64);
if(P!==299903||D!==8||W!==12819||R.best!==248||R.path.at(-1).join()!=="15,248,26126,616")throw Error("anchor");
console.log({P,D,W,...R});

```
