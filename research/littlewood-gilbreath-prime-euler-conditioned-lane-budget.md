# An Euler condition halves the named Gilbreath lane budget on actual prime windows

This tests the [coarse-bank Euler replay](https://github.com/eliottcassidy2000/abstract-structures/blob/2309c9cf97bd3f899a2e28f17ca64c780a193ce7/abstract-concepts/gilbreath-terminal-bank-exact-replay-period.md) on consecutive odd primes, not arbitrary period words. The [unconditioned rank-phase test](https://github.com/eliottcassidy2000/math/blob/693ec581301fbbda2c9f767043e2b6b9e7418c37/research/lagrange-gilbreath-terminal-lanes-rank-phase-saturation.md) finds all 256 lane masks for 8 lanes. When the input is promised to be a 16-step Euler window, the answer changes sharply.

Write x_i for bit 1 of the i-th odd prime (3 has index zero). Put e_i=x_i XOR x_(i+8). The 8-vector of lane voltages over L=16 or 32 is v_j=x_(i+j) XOR x_(i+j+L), by telescoping. Form the smaller-bank edge labels exactly as in the replay card, with endpoint bit e_i and r=1,...,log2(L)-1 reserved bits evaluated with the endpoint set back to x_i. Call a window Euler when the L consecutive edges have all L labels. Since this traverses every edge of a balanced directed graph once, start and final coarse state coincide.

For L=16, through 30,000,000 the eight rank phases have respectively 83, 82, 105, 105, 105, 98, 95, 90 Euler windows. First start 1087. All eight phases realize exactly the same 13 lane masks (decimal, lane 0 least significant):
`
17 34 51 68 102 119 136 153 187 204 221 238 255
`
Every mask is a nonzero doubled four-bit word. In fact these are all the possible masks even on arbitrary inputs under the 16-step Euler promise, by the independent quotient replay below. There are only four distinct lane reads because lane j always agrees with j+4. Each one of the four antipodal pairs occurs as the exact support at every rank phase, so a strategy that must **actually read** an odd lane needs four reads in the worst case; if merely naming a guaranteed odd lane without reading it is permitted, three suffice and are necessary. Including the 16-step Euler promise as part of the input is critical; these budgets do not pay to verify it.

At L=32 there is no Euler window in the same finite prime prefix. The largest distinct-label count is 31, first achieved at start 610763. This is only a finite check and does not exclude arbitrarily late prime Euler windows or supply a conclusion on the integer Gilbreath wall.

## Replays

Odd-prime sieve (run once with L=16 and r<=3 as shown; for the second case change to L=32 and r<=4).
~~~js
const N=30000000,n=8,L=16;const c=new Uint8Array(N+1);for(let i=3;i*i<=N;i+=2)if(!c[i])for(let j=i*i;j<=N;j+=2*i)c[j]=1;
const P=[],x=[];for(let i=3;i<=N;i+=2)if(!c[i]){P.push(i);x.push((i>>1)&1)}
const bits=Uint8Array.from(x);const a=new Uint8Array(x.length-n);for(let i=0;i<a.length;i++){let v=x[i]^x[i+n];for(let r=1;r<=3;r++){let m=n-r,b=0;for(let j=m;;j=(j-1)&m){let t=r+j;b^=bits[i+(t===n?0:t)];if(j===0)break}v|=b<<r}a[i]=v}
const freq=new Int32Array(32);let distinct=0;for(let j=0;j<L;j++)if(freq[a[j]]++===0)distinct++;
const Q=Array.from({length:n},()=>new Map), B=Array(n).fill(0), unrestricted=Array.from({length:n},()=>new Map);let first=0,max=0,arg=0;
for(let i=0;i+L+n<=x.length;i++){
 let w=0;for(let j=0;j<n;j++)w|=(bits[i+j]^bits[i+L+j])<<j;
 let r=i%n;if(!unrestricted[r].has(w))unrestricted[r].set(w,P[i]);
 if(distinct>max){max=distinct;arg=P[i]}; if(distinct===L){B[r]++;if(!Q[r].has(w))Q[r].set(w,P[i]);if(!first)first=P[i]}
 if(--freq[a[i]]===0)distinct--;if(freq[a[i+L]]++===0)distinct++;
}
console.log({first,B,max,arg,counts:Q.map(m=>m.size),firstFull:unrestricted.map(m=>Math.max(...m.values())),holes:Q.map(m=>[0,1,2,4,8,16,32,64,128].filter(w=>!m.has(w)))});
~~~

Synthetic quotient replay. Initial representatives are valid because the next coarse label after each endpoint input is constant across each fiber; this can also be checked by replaying both inputs on all 256 states. Enumerate all 16-bit endpoint words and all eight coarse initial states, discarding any repeated edge:
~~~js
const n=8,L=16;
function v(u,e){let z=e;for(let r=1;r<=3;r++)for(let m=n-r,j=m;;j=(j-1)&m){z^=(((u>>((r+j)%n))&1)<<r);if(!j)break}return z}
let U=new Map;for(let u=0;u<256;u++)U.set(v(u,0),u);
const W=new Set;let count=0;
for(let E=0;E<65536;E++)for(let init of U.values()){
 let u=init, seen=0,k=0;
 for(;k<L;k++){let e=(E>>k)&1,b=1<<v(u,e);if(seen&b)break;seen|=b;u=(u>>1)|(((u&1)^e)<<7)}
 if(k===L){count++;W.add((E^(E>>8))&255)}
}
console.log(count,[...W].sort((a,b)=>a-b));
~~~
