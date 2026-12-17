# Exact maximal eventual periods of the 23# and 29# Gilbreath wheels

Both wheels attain their full time-period bounds: **8192(2^540−1)** at 23#, and **32768(2^540−1)** at 29#. This holds for the cyclic tail and the whole recurrent row with original spatial addresses. It is about the finite sieve wheels, not the actual prime sequence.

The [binary-wall and preperiod proof](https://github.com/eliottcassidy2000/math/blob/b89d6ce77b7785761c3f93e0dc2789fb43767f86/research/hardy-gilbreath-primorial-wheels-exact-time-preperiod.md) gives preperiod \(B=2^{v_2(L)}\) and whole-row upper bound \(B(2^{540}-1)\), where \(L\) is the number of spatial gaps. To certify the lower bound for the billion-cell 29# row, it suffices to carry **one of 16,384 interleaved strands**, not a billion-bit state.

Write \(H=B/2\) and \(T=1+S\) for the normalized parity fold. The identity \(T^H=1+S^H\) means that on gap indices \(0,H,2H,\ldots\), sampled time is the same rule on a shorter cycle of length \(L/H\). Start two sampled steps later, which is exactly the first recurrent time \(B\). The replay shows that the strand has sampled period \(2(2^{540}-1)\): jumping by this bound fixes it, and dividing by any prime factor of the bound does not. For the full time period \(P\), the sampled period divides \(P/\gcd(P,H)\). Since \(P\mid B(2^{540}-1)\), the strand forces all odd factors and the entire binary factor of the full period.

## Skipping blocks without omitting any strand index

For 29#, reuse the 23# wheel. In each block of 128 endpoints, record how many lie in each residue class mod 29. A circumference shift changes which bucket is removed. The count in that bucket gives an exact rank jump: skip the block if no required strand index falls inside; otherwise generate the retained gaps only in that block. At a requested endpoint recover its preceding retained endpoint by walking backward over divisible endpoints, including over the seam if needed. This is an exact rank-select construction, not a statistical sample of the evolutionary period. The resulting strands have only 8,910 and 62,370 bits. A separate direct streaming pass gave the full sampled period on each of the first eight strands of both wheels.

The factorization can be found in [Cunningham factor tables](https://homes.cerias.purdue.edu/~ssw/cun/index); the replay independently checks divisibility, completeness, and each listed factor by deterministic 64-bit Miller–Rabin. It then uses one circular shift and XOR per set exponent bit rather than iterating time.

```js
function gcd(x,y){while(y)[x,y]=[y,x%y];return x<0n?-x:x}
function pow(x,k,n){let t=1n;for(x=(x%n+n)%n;k;k>>=1n,x=x*x%n)if(k&1n)t=t*x%n;return t}
function prime(x){if(x<2n)return false;for(let p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(x===p)return true;if(x%p===0n)return false;}let d=x-1n,s=0;while(!(d&1n)){d>>=1n;s++;}for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){if(a%x===0n)continue;let z=pow(a,d,x);if(z===1n||z===x-1n)continue;let ok=false;for(let i=1;i<s;i++){z=z*z%x;if(z===x-1n){ok=true;break;}}if(!ok)return false;}return true}
const Fac=[3n,5n,7n,11n,13n,19n,31n,37n,41n,61n,73n,109n,151n,181n,271n,331n,541n,631n,811n,1321n,15121n,23311n,30241n,49681n,54001n,87211n,246241n,262657n,279073n,348031n,18837001n,29247661n,49971617830801n,165041853060421n,385838642647891n,166242935471754241n];
const Q=(1n<<540n)-1n;let zz=Q;for(const p of Fac){if(!prime(p)||zz%p)throw Error("bad factor "+p);while(zz%p===0n)zz/=p;}if(zz!==1n)throw Error("incomplete factors");
function wheel(last){
 let g=new Uint8Array([2]);
 for(const p of [3,5,7,11,13,17,19,23].filter(x=>x<=last)){const f=new Uint8Array(g.length*(p-1));let d=0,r=1,j=0;for(let i=0;i<p;i++)for(let k=0;k<g.length;k++){const x=g[k];d+=x;r+=x;if(r>=p)r%=p;if(r){f[j++]=d;d=0;}}if(j!==f.length||d)throw Error('wheel');g=f;}
 return g;
}
function strand29(g){
 const p=29,L=g.length,block=128,blocks=Math.ceil(L/block),H=16384,N=L*28;
 const start=new Uint32Array(blocks), tab=new Uint8Array(blocks*p),W=new Uint8Array(N/H);
 let s=1;
 for(let b=0;b<blocks;b++){start[b]=s;let lo=b*block,hi=Math.min(lo+block,L);for(let k=lo;k<hi;k++){s+=g[k];tab[b*p+s%p]++;}}
 const width=s-1;let j=0,t=0;
 for(let c=0;c<p;c++){
  const off=(c*width)%p,bad=(p-off)%p;
  for(let b=0;b<blocks;b++){
   const lo=b*block,hi=Math.min(lo+block,L),n=hi-lo-tab[b*p+bad];
   if(t<j+n){
    for(let k=lo,z=start[b]+off;k<hi;k++){
     z+=g[k];if(z%p===0)continue;
     if(j===t){let gap=g[k],r=z-g[k],i=k-1;
      while(r%p===0){if(i<0)i=L-1;gap+=g[i];r-=g[i--];}
      W[t/H]=(gap>>1)&1;t+=H;
     }j++;
    }
   }else j+=n;
  }
 }
 if(j!==N||t!==N)throw Error("rank skip");
 return W;
}
function calc(B,m,W){
 const M=BigInt(m),mask=(1n<<M)-1n;
 function T(e,v){let s=1n;for(;e;e>>=1n,s=2n*s%M)if(e&1n)v^=((v<<s)&mask)|(v>>(M-s));return v;}
 let hex=[],H='0123456789abcdef';for(let i=0;i<W.length;i+=4)hex.push(H[W[i]|(W[i+1]||0)*2|(W[i+2]||0)*4|(W[i+3]||0)*8]);
 let v=BigInt('0x'+hex.reverse().join('')),w=T(2n,v);
 if(T(2n*Q,w)!==w)throw Error("bound");
 let q=2n*Q;
 for(const p of [2n,...Fac])while(q%p===0n&&T(q/p,w)===w)q/=p;
 return {halfPeriod:String(q),smaller: q!==2n*Q, factors:[2n,...Fac].filter(p=>q%p===0n).map(String)};
}
const G=wheel(23);
const X=Uint8Array.from({length:G.length/4096},(_,i)=>G[i*4096]>>1&1);
const Y=strand29(G);
if(X.length!==8910||Y.length!==62370||calc(8192,X.length,X).smaller||calc(32768,Y.length,Y).smaller)throw Error("period certificate");

```
