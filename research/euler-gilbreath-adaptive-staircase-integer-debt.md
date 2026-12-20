# Adaptive Gilbreath staircase: charge the incoming integer debt, not the full cap

The [robust append staircase](https://github.com/eliottcassidy2000/math/blob/100084fa7761d8470f0c0590d9419034895c5c9e/research/gilbreath-robust-multiple-append-staircase-certificate.md) gives one certificate for every bounded continuation of an actual prime prefix. We can spend a shorter band by propagating honest integer intervals up to the binary tail and then switching to the exact Pascal parity bank. At the prefix ending at 99,991 this proves **108, 83, 53, 31** arbitrary appends at caps 16,32,64,128, improving 104,79,51,30. These are wall-only certificates; this smaller budget does not assert the earlier no-hole conclusion.

Maintain intervals for each old right-diagonal entry. During the next append the feed starts in [1,H]. For a feed in [l,u] and old driver in [a,b], the updated feed lies in
`[max(0,a−u,l−b), max(u−a,b−l)]`.
This is the exact one-gate interval envelope ignoring correlations. The feed before the subtraction becomes the new driver and is stored, with its own bounds. Continue until the last old driver with upper bound >1 has passed. If the current feed upper bound is U>1, require only U−1 ones in the remaining band, in the worst feasible parity history. Each actual one subtracts one while the feed exceeds 1, and once binary it stays binary. Within this band the feed cannot exceed U, so storing [0,U] there is safe. Beyond the band store [0,1]. If U≤1 no band is needed. As in the source proof, the parity after t appends is the t-fold prefix XOR of the seed plus one of the first t-column Pascal patterns, independently of all height bounds. Its exact minimum ones on the proposed band applies to every actual integer history. The induction thus includes the leading value at each newly appended prime position, assuming earlier values at the initial prefix have been checked.

At cap 16 the first supposedly full-price band actually receives U=3, so two guaranteed ones suffice and the boundary moves only from 8 to 10. Subsequent band prices are allowed to return toward the cap; the argument does not extrapolate this particular first-band gain. The method combines the local integer staircase bounds with the named Pascal phase, using each only where it is useful. The limiting requirement remains a renewal bound in actual prime prefixes, not a proof from this finite certificate.

Exact replay:
```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}
function polar(c0,c1,t){let w=c0.length;if(!t)return c0.reduce((a,b)=>a+b,0);if(t===w)return c0.reduce((a,b,j)=>a+Math.min(b,c1[j]),0);
 const n=w/2,a=new Int32Array(n),b=new Int32Array(n);
 for(let i=0;i<n;i++){if(t<=n){a[i]=c0[i]+c0[i+n];b[i]=c1[i]+c1[i+n];}
 else {a[i]=Math.min(c0[i]+c0[i+n],c1[i]+c1[i+n]);b[i]=Math.min(c0[i]+c1[i+n],c1[i]+c0[i+n]);}}
 return polar(a,b,t<=n?t:t-n);
}

function hybrid(A,H){
 const L=A.length;let lo=Uint16Array.from(A),hi=Uint16Array.from(A),V=Uint8Array.from(A,a=>a&1),bands=[];
 for(let t=0;t<L;t++){
  let j=0;for(let i=0;i<L;i++)if(hi[i]>1)j=i+1;
  let low=1,up=H;
  let lnext=new Uint16Array(L),hnext=new Uint16Array(L);
  for(let i=0;i<j;i++){
   lnext[i]=low;hnext[i]=up;let a=lo[i],b=hi[i];
   [low,up]=[Math.max(0,a-up,low-b),Math.max(up-a,b-low)]
  }
  if(up<=1){bands.push([j,j,up]);}
  else{
   let w=1;while(w<t)w*=2;const a=new Int32Array(w),b=new Int32Array(w),start=j,need=up-1;
   for(;j<L;j++){
    lnext[j]=0;hnext[j]=up;
    const z=j&(w-1);if(V[j])a[z]++;else b[z]++;
    if(polar(a,b,t)>=need){j++;break;}
   }
   if(polar(a,b,t)<need)return {h:bands.length,bands};
   bands.push([start,j,up]);
  }
  for(let i=j;i<L;i++)hnext[i]=1;
  lo=lnext;hi=hnext;let z=0;for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
 return {h:bands.length,bands};
}

const [p,A]=diagonal(100000);
if(p!==99991||[16,32,64,128].map(H=>hybrid(A,H).h).join()!=="108,83,53,31")
 throw Error("hybrid census");
```


## Taper the outgoing heights inside each band

The [streamed parity bank and odd-period seed](https://github.com/eliottcassidy2000/math/blob/fddd803ce776963cf87f59d5e6f715be717c2c41/research/gilbreath-odd-period-staircase-renewal-and-streaming-pascal.md) suggest a stronger local handoff. Instead of storing upper bound U uniformly over the whole just-spent band, at position j store max(1,U−m_j), where m_j is the exact minimum number of ones over the *preceding* part of that band. This is justified directly: for any possible prefix the true feed before the j-th subtraction is at most max(1,U−its actual one count), hence at most the proposed bound. The streaming bank already supplies m_j, so the improvement is free in asymptotic work and retains all previous certificates by induction (the end-of-band threshold is unchanged for the same incoming U, and all new driver boxes are contained in the old ones).

In the code this replaces the band assignment hnext[j]=up by hnext[j]=Math.max(1,up-cur), where cur is the already accumulated count before calling read(j,V[j]). In an independent replay it gives the same four horizons (108,83,53,31) at 99,991: smaller interior envelopes do not automatically change when the next band finishes. But the shape of the stored heights is stronger, and can support other observer tests while the band advances. This does not create an unconditional supply of new bands in actual prime prefixes.
