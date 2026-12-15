# One dyadic stride for every capped future Gilbreath age

This strengthens [Fermat's shared-clock sparse cooling](https://github.com/eliottcassidy2000/math/blob/7f9ff4ff1533e70e29dd59f8834efe82f0d2423b/research/fermat-gilbreath-shared-clock-sparse-cooling-certificate.md) using the same old difference tape, not any future carry or prime prediction.

Let the initial cold suffix X have length W, let P be the next power of two at least the requested horizon T, and let D=1+S in characteristic two, where S is the shift toward the old apex. Fermat's old tape is E=D^P X, or E_j=X_j XOR X_(j+P). If Y_s is the parity suffix at age s, then E=D^(P+s)Y_s on the valid old coordinates. Apply the **complementary power**, not the widening stencil:
```
D^(P−s)E = D^(2P)Y_s = Y_s + S^(2P)Y_s.
```
Thus at every age 0≤s<T, the same old E supplies a set of two-tap parity equations on Y_s, with common stride 2P. Observations j are valid when j+P−s<length(E). The exponent P−s only changes which old E bits are queried. No incoming parity appears. This is exact, even though the D^(P+s) stencil itself may have many taps.

For a window of equations j=a,…,b, link j to j+2P and label the link by the corresponding filtered bit. Each component is a path in a residue class mod 2P. Starting it at zero gives a cumulative XOR word; starting at one gives its complement. The exact minimum count of ones consistent with **these equations** on [a,b+2P] is the sum over components of the smaller of the two counts. Unconstrained isolated sites contribute zero. This takes one pass and uses the zeros too: an equality link can force a previously inferred one to propagate further along the residue path. The result is not a claim that a minimizing completion is realized by actual incoming carries.

Use the first sufficient window with at least H−1 inferred ones, where H is the verified global height cap from the starting edge and the assumed cap on future half-gaps. Those cells are in the cold part of the existing age-s suffix, so an odd parity there is the integer one. These ones cool the new carry as in Fermat's induction; advance to b+2P+1. Also keep the original sufficient test and take whichever gives the earlier advance at each age. An earlier cold boundary never worsens the subsequent search because a later admissible window is contained in the earlier available region. Initially the full apex must be one, as in the original forecast, and the starting suffix must really be cold. None of this proves either a global gap cap or the all-prime conjecture.

## Actual-prime replay through 100,000

Here B denotes the future **half-gap** cap. The eligibility test reads the actual future primes only to check that cap; it does not affect the forecast.

| Horizon | B | Eligible | Certified among eligible | Last uncertified start (eligible or not) |
|---:|---:|---:|---:|---:|
|4|16|8841|8654|1187|
|4|32|9582|9245|2383|
|4|64|9586|8964|5003|
|8|16|8140|7716|3181|
|8|32|9574|8835|5881|
|8|64|9582|8250|11251|

At horizon eight and full gaps at most 64, this raises the finite coverage from 6,219 to **8,835** eligible starts, and moves the last uncertified start from 32,503 to **5,881**. A separate replay of 5,376 bit equations across all eight-bit inputs at clocks 1,2,4 confirmed the same two-tap identity.

```js
function census(N=100000,caps=[16,32,64],Ts=[4,8]){
 const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const stats=Ts.flatMap(T=>caps.map(B=>({T,B,starts:0,cert:0,actual:0,both:0,first:null,lastMiss:null})));
 const A=new Uint32Array(p.length);const pop=i=>{let n=0;while(i){i&=i-1;n++;}return n};let L=0;
 for(let i=2;i<p.length;i++){
   let a=(p[i]-p[i-1])/2,hot=-1,M=1;
   for(let j=0;j<=L;j++){const o=A[j];A[j]=a;M=Math.max(M,a);if(a>1)hot=j;a=Math.abs(a-o);}
   L++;if(A[L-1]>1)throw Error('initial apex');
   const m=hot+1,W=L-m;
   for(const r of stats){
     if(i+r.T>=p.length||!W)continue;r.starts++;
     let eligible=true;for(let j=i+1;j<=i+r.T;j++)if((p[j]-p[j-1])/2>r.B)eligible=false;
     if(eligible)r.actual++;
     const H=Math.max(M,r.B);let P=1;while(P<r.T)P*=2;
     let b=0,ok=true,tape=new Uint8Array(Math.max(0,W-P));
     for(let j=0;j<tape.length;j++)tape[j]=A[m+j]^A[m+j+P];
     for(let s=0;s<r.T;s++){
      const gain=2**(1+pop(s))*(H-2)+1;
      let hits=0,k=b;for(;k<tape.length;k++){hits+=tape[k];if(hits>=gain)break;}
      let next=k<tape.length?k+P+s+1:Infinity;
      const power=P-s,off=[];for(let j=power;;j=(j-1)&power){off.push(j);if(!j)break;}
      let ones=0;const stride=2*P,phase=new Uint8Array(stride),zero=new Uint32Array(stride).fill(1),one=new Uint32Array(stride);
      for(let l=b;l+power<tape.length&&l+stride+1<next;l++){
        let e=0;for(const j of off)e^=tape[l+j];
        const c=l%stride, old=Math.min(zero[c],one[c]);
        phase[c]^=e; if(phase[c])one[c]++;else zero[c]++;
        ones+=Math.min(zero[c],one[c])-old;
        if(ones>=H-1){next=l+stride+1;break;}
      }
      if(!Number.isFinite(next)){ok=false;break;}b=next;
     }
     if(ok){r.cert++;if(eligible)r.both++;if(r.first===null)r.first=p[i];}
     else r.lastMiss=p[i];
   }
 }
 return stats;
}

console.log(census());
```
