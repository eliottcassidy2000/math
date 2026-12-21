# The cap-two handoff: 223 distinct readings on the million-gap panel

[Weil's endpoint height box](https://github.com/eliottcassidy2000/math/blob/2288117dc3747757b4a7a27c1bca418c5e9fcfe7/research/weil-gilbreath-joint-height-decimated-ending-82-tail.md) and [Nemenyi's first-odd cap-two handoff](https://github.com/eliottcassidy2000/math/blob/d532e9753e5200bbc9da1cb8f166d2b920b3d02d/research/nemenyi-gilbreath-cap-two-decimated-ending-adaptive-certificate.md) compose at row 144. The stride-32 tail still uses exactly 82 ending labels, but the full bank, including the height reads, uses **223 distinct labels** instead of 225. This is one fewer than the 224 cap-only stride-32 budget and shortens its lookback from 7,136 to 2,592. The contiguous joint bank is cheaper still, at **221** labels, including the entering prime, and lookback 219.

Let x_r be the new edge value before comparison against the old driver d_r. From the independently supplied finite caps through row 143 and clean parities, use Weil's exact independent interval recurrence to obtain U≥x_144. The required ending labels are b_(j−144) through b_(j+1): the entering gap parity is b_(j+1) XOR b_j and driver parity at r is Δ^(r+1)b_j, where b_j=(p_j−1)/2 mod 2.

Assume the old row-144 slice is capped by 2. Before the first selected odd driver, all folds preserve the upper bound max(2,U). That first selected odd is a 1. Its ancestral base contains a 1, as an all-even slice has no odd descendants. All subsequent nested old driver cones contain that same strict seed, so [Riemann's extreme-shelter law](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md) rules out 2 for each. Each selected one, including the first, reduces the bound by one until {0,1} is absorbing. Thus max(1,U−1) selected ones suffice. The binary reset at row 146 is not used.

For dyadic stride L, the discrete derivative at order a on the sampled endings equals the individual driver parity at depth aL−1, by the binomial rule in characteristic 2. Count only these depths at or above 144. On the prime panel 3 through 16,290,089:

| stride | tail labels | min eligible j | first equality j, prime | U / ones | total labels |
|---:|---:|---:|---:|---:|---:|
| 1 | 220 | 219 | 435092, 6347381 | 27 / 26 | 221 |
| 32 | 82 | 2592 | 191112, 2618281 | 30 / 29 | 223 |

At stride 32 the five shared offsets are 0,32,64,96,128, so the total is 146+82−5. The 81-label prefix only gives 28 ones at the equality endpoint. The replay also rejects the immediately shorter contiguous bank; each minimum is specific to its supplied box and design, not all possible observers. Earlier endpoints retain the earlier panel checks. A verified finite cap of 2 is still an input; no recurrence of such a slice on new prime ranges is proved.

```js
console.log((()=>{
const N=1048576,M=16290089,C=new Uint8Array(M+1),p=[],R=144,J=145,W=N>>>5;
for(let q=3;q*q<=M;q+=2)if(!C[q])for(let t=q*q;t<=M;t+=2*q)C[t]=1;
for(let q=3;q<=M;q+=2)if(!C[q])p.push(q);
if(p.length!==N+1)throw Error(p.length);
const a=new Uint8Array(N),lo=new Uint8Array(N),hi=new Uint8Array(N),caps=[];
for(let j=0;j<N;j++)a[j]=(p[j+1]-p[j])/2;
const b=a.map(x=>x&1);
for(let j=J;j<N;j++){lo[j]=b[j];hi[j]=77-((77^b[j])&1);}
for(let r=0;r<=R;r++){
 let cap=0;
 for(let i=0;i<N-r;i++)cap=Math.max(cap,a[i]);
 caps.push(cap);
 if(r===R)break;
 for(let j=J;j<N;j++){const s=b[j-1-r],t=cap-((cap^s)&1),l=lo[j],u=hi[j];lo[j]=Math.max((l^s)&1,s-u,l-t);hi[j]=Math.max(Math.abs(l-t),Math.abs(u-s));}
 for(let i=0;i<N-r-1;i++){a[i]=Math.abs(a[i+1]-a[i]);b[i]^=b[i+1];}
}
let out=[];
for(const L of [1,32]){
 const A=new Uint32Array(W),D=Array.from({length:9},()=>new Uint32Array(W)), need=Array.from({length:9},()=>new Uint32Array(W));
 for(let j=0;j<N;j++){if((p[j]>>1)&1)A[j>>>5]|=1<<(j&31);if(j>=J){const h=Math.max(1,hi[j]-1);for(let k=0;k<9;k++)if((h>>k)&1)need[k][j>>>5]|=1<<(j&31);}}
 const d=L>>>5,s=L&31,first=Math.ceil((R+1)/L);
 const scan=(r)=>{let fails=0,min=1000,j0=-1,firstFail=-1;for(let j=Math.max(J,r*L);j<N;j++){let v=0;for(let t=0;t<9;t++)v|=((D[t][j>>>5]>>>(j&31))&1)<<t;const z=v-Math.max(1,hi[j]-1);if(z<0){fails++;if(firstFail<0)firstFail=j;}if(z<min){min=z;j0=j;}}
 return {reads:r+1,lookback:r*L,min,j0,p:p[j0],incoming:hi[j0],odd:min+Math.max(1,hi[j0]-1),fails,firstFail,pFail:p[firstFail],total:146+r-Math.min(r,Math.floor(144/L))};};
 let prev=null; for(let r=0;r<231;r++){
 if(r>=first){
 let any=0;
 const begin=Math.max(J,r*L);for(let w=begin>>>5;w<W;w++){let x=A[w];for(let t=0;x;t++){const z=D[t][w];D[t][w]=z^x;x&=z;}let lt=0;for(let t=0;t<9;t++)lt=(lt&~(D[t][w]^need[t][w]))|(~D[t][w]&need[t][w]);any|=w===(begin>>>5)?lt&(-1<<(begin&31)):lt;}
 if(any===0){out.push({L,pass:scan(r),prev});;break;}
 if(r>=first)prev=r;if(r===231-1)out.push({L,pass:null,last:scan(r)});
 }
 for(let w=W-1;w>=d;w--){const i=w-d;A[w]^=s?((A[i]<<s)|(i?A[i-1]>>>(32-s):0)):A[i];}
 }
}
return {N,M,J,capsMax:Math.max(...caps),capR:caps[R],prevCap:caps[R-1],out};
})())
```
