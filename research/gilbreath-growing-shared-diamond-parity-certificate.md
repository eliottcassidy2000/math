# The growing parity staircase can retain the shared parent

The [growing one-row parity boxes](https://github.com/eliottcassidy2000/math/blob/1b7ffb51311f6dce5a56c3edc53d1b2f0d410e28/research/gilbreath-fixed-parity-growing-staircase-robust-heights.md) certify all compatible magnitudes while keeping exact gap parities. [Euler's seven cap flags](https://github.com/eliottcassidy2000/math/blob/a643c486be472de591db1a9a6a70b2be334faf4e/research/euler-gilbreath-parity-seven-cap-exceptions.md) supply a sparse magnitude menu. Combine these with [Gauss's shared-parent diamond](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) rather than treating the two parents independently.

**Growing update.** Write A_(t,i) for the right-edge entry at depth i after t appends. Before setting the new box for A_(t,i+1), intersect its one-row box with the exact diamond hull of the boxes for A_(t,i-1), A_(t-1,i-1), and A_(t-2,i-1). The diamond identity is
```
 | |u-v| - |v-w| | = min(|u-w|, |u+w-2v|).
```
For its upper endpoint use v at its two extremes; for each, maximize the radius difference by pairing a far allowed point with a near allowed point. For its lower endpoint use the smaller of the two separate distances to zero in the right-hand side. U-W is a step-two interval. U+W-2V is also step two if U or W is nonsingleton (translations of a step-two interval of at least two points by multiples of 4 touch on that lattice); if both are singleton, it is step four. Taking min of two minima is exact here. The forced output parity is still the XOR of the outside input parities. Both conservative boxes contain every legal value, so the intersection is safe and retains exact parity. On the first new append there is no older diagonal, so that update uses just one row.

In the binary tail the one-row box is already a singleton, so neither the two-row rule nor storage of older integer heights is needed there. Once the final value is a known bit, append it and rotate the three buffers; this preserves the growing certificate. Each new interval is a subset of the one-row-only interval by induction, so the new rule cannot shorten the old certificate. This is a certificate for all compatible magnitude strings, not an extrapolation about the prime parity tape.

**Finite prime examples.** At the prefix through 997 and cap 32, the shared-diamond method certifies 116 append parities, versus 44 with one row. From 9,973 at cap 128, the horizon rises from 458 to **1,354**, and at cap 64 it certifies all 1,999 parities tested, versus 704 with one row. Here the parities come from the actual subsequent primes; compatible magnitudes are arbitrary under the cap. At the prefix through 99,991 and cap 64, the diamond certifies all **10,000** tested appends through **219,761**, including the actual half-gaps (maximum 43); the one-row run stops at 8,114. The 10,000 result is a lower bound on this certificate's horizon, not a failure at the next stage. A first failed box is not an actual counterexample.

**Independent checks:** all 15,625 triples of parity intervals with endpoints 0,...,8 agree with the diamond extrema by brute enumeration. Among 3,000 synthetic growing-edge cases the shared-diamond certificate strictly increased the safe horizon in 1,674; four independent compatible magnitude continuations at each predicted safe horizon were checked literally. No invalid passage was found.

Archive links: [the two-stride wall bound](https://github.com/eliottcassidy2000/math/blob/75b63f10ee998602a1fce9d8e7c1f58be449a41e/research/hadamard-gilbreath-two-stride-wall-certificate.md) retains the actual middle cancellation; [the BSD two-corner certificate](https://github.com/eliottcassidy2000/math/blob/5fe7da87a637e4985ee9a99c967d754dfe8fa051/research/bsd-log-weighted-all-prime-ferrers-two-corners.md) likewise uses an endpoint reduction without losing shared variables; the [Gilbreath live-band paired path](https://github.com/eliottcassidy2000/math/blob/ad68dc7d33f9b56085017cb6202b2575c5cdee41/research/gilbreath-live-band-first-wheel-threshold-synchronous-pascal.md) preserves the older comparison register at each shared step.

```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}



function gapAbs(l,u,m=2){if(l>0)return l;if(u<0)return -u;const r=((l%m)+m)%m;return Math.min(r,m-r);}
function diamond(al,ah,bl,bh,cl,ch){
 const low=Math.min(gapAbs(al-ch,ah-cl),gapAbs(al+cl-2*bh,ah+ch-2*bl,al===ah&&cl===ch?4:2));
 function at(b){return Math.max(Math.max(ah-b,b-al)-gapAbs(cl-b,ch-b),Math.max(ch-b,b-cl)-gapAbs(al-b,ah-b));}
 return [low,Math.max(at(bl),at(bh))];
}
function diamondGrow(A,par,cap){
 const N=A.length+par.length,K=(N+31)>>5;
 let lo=new Uint32Array(N),hi=new Uint32Array(N),olo=new Uint32Array(N),ohi=new Uint32Array(N),nl=new Uint32Array(N),nh=new Uint32Array(N);
 let W=new Uint32Array(K),O=new Uint32Array(K),Q=new Uint32Array(K);lo.set(A);hi.set(A);let hot=-1,oldHot=-1;
 const msk=k=>k===32?-1:(1<<k)-1;
 for(let i=0;i<A.length;i++){if(A[i]&1)W[i>>>5]|=1<<(i&31);if(A[i]>1)hot=i;}
 const pre=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 let gains=0,visits=0;
 for(let t=0;t<par.length;t++){
  const L=A.length+t,want=par[t],H=typeof cap==="function"?cap(t):cap;let a=want?1:2,b=H-((H^want)&1);
  if(b<a||H>0xffffffff)throw Error("no legal feeds");
  let j=0,next=-1,u=0,v=0;
  for(;j<L&&(j<=hot||b>1);j++){
   const p=j>>>5,o=j&31,bit=(W[p]>>>o)&1,c=j<=hot?lo[j]:bit,d=j<=hot?hi[j]:bit,r=(a^c)&1;
   nl[j]=a;nh[j]=b;if(b>1)next=j;
   Q[p]=(Q[p]&~(1<<o))|((a&1)<<o);
   let m=Math.max(0,c-b,a-d),M=Math.max(b-c,d-a);
   a=m+((m^r)&1);b=M;
   if(t>0&&j>0){
    const k=j-1,e=(O[k>>>5]>>>(k&31))&1;
    const [l,h]=diamond(nl[k],nh[k],u,v,k<=oldHot?olo[k]:e,k<=oldHot?ohi[k]:e);
    if(l>a||h<b)gains++;a=Math.max(a,l);b=Math.min(b,h);if(a>b)throw Error("empty intersection");
   }
   u=c;v=d;visits++;
  }
  if(j===L&&b>1)return {h:t,fail:b,visits,gains};
  for(;j<L;){
   const o=j&31,k=Math.min(32-o,L-j),p=j>>>5,mask=msk(k),
         x=(W[p]>>>o)&mask,y=pre(x),out=((y<<1)^(-a))&mask;
   Q[p]=(Q[p]&~(mask<<o))|(out<<o);a^=(y>>>(k-1))&1;b=a;j+=k;
  }
  Q[L>>>5]=(Q[L>>>5]&~(1<<(L&31)))|((a&1)<<(L&31));
  [O,W,Q]=[W,Q,O];[olo,lo,nl]=[lo,nl,olo];[ohi,hi,nh]=[hi,nh,ohi];
  oldHot=hot;hot=next;
 }
 return {h:par.length,visits,gains};
}
for(const [seed,H,want] of [[1000,32,116],[10000,64,1999],[10000,128,1354]]){
 const [q,A]=diagonal(seed),P=primes(3*seed),i=P.indexOf(q);
 const G=P.slice(i+1,i+2000).map((p,j)=>((p-P[i+j])/2)&1);
 if(diamondGrow(A,G,H).h!==want)throw Error("shared diamond receipt "+[q,H,want]);
}
// Longer receipt:
const [Q,A0]=diagonal(100000),P=primes(260000),i=P.indexOf(Q);
const G=P.slice(i+1,i+10001).map((p,j)=>(p-P[i+j])/2);
if(G.length!==10000||P[i+10000]!==219761||Math.max(...G)!==43||
   diamondGrow(A0,G.map(a=>a&1),64).h!==10000)throw Error("long shared-diamond receipt");
```
