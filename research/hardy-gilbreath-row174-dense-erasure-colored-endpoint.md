# One shared frontier forces the endpoint under any one dense-prime erasure

Independent endpoint check accompanying [Hadamard's complete dense one-erasure row certificate](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md). All odd prime tests but at most one are present. The supplied data are the coarse bands of the first 8,388,608 half-gaps starting at 3; neither an endpoint nor the identity of the erased prime is required by this test. The final reachable set consists of **exactly 148,948,157**. At any layer the total frontier, over all erased primes simultaneously, contains at most **two position/color records** after wildcard compression. This is only the endpoint part of the proof, complementary to [the fixed-endpoint row replay](https://github.com/eliottcassidy2000/math/blob/c09d515c68a6b6a71260a8fc430d65c16f1432e7/research/gilbreath-eight-million-one-erased-prime-fixed-endpoint.md).

Every odd candidate position is either an actual prime, an odd prime power with its underlying test erased, or forbidden (if divisible by at least two distinct primes). Keep one set of admissible erasure labels at each reachable position. A route using only primes is a wildcard: it survives any erasure, so it subsumes the other colors at that same position. A prime step carries all labels; an odd prime-power step intersects them with its unique underlying prime. Equal positions merge by union. This is exact by induction on the number of bands, since future transitions depend only on the position and label, not on the route that reached them. The sum of the upper bands bounds every possible position by 164,310,829; the sieve is above that bound. No real prime gap enters the frontier after coarse-band creation.

The simultaneous replay does not check row values, and it doesn't claim a sparse robust prime bank or an asymptotic theorem. Combined with a fixed-endpoint upper, it removes the need to supply the endpoint without checking one full path table per erased prime.

```js
function erased(){
const N=8388608,L=183000000, sieve=new Uint8Array((L>>1)+1),lo=new Uint8Array(N),hi=lo.slice(),P=[],pow=new Map();
for(let p=3;p*p<L;p+=2)if(!sieve[p>>1]){P.push(p);for(let t=p*p;t<=L;t+=2*p)sieve[t>>1]=1;for(let t=p*p;t<=L;t*=p)pow.set(t,p);}
let j=0,pr=0,max=3;
for(let p=3;p<L;p+=2)if(!sieve[p>>1]){if(pr){let g=(p-pr)/2,a=g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1);lo[j]=a;hi[j]=g<3?a:a+2;max+=2*hi[j];if(++j===N){pr=p;break;}}pr=p;}
if(j!==N||max>=L||pr!==148948157)throw Error(JSON.stringify({j,max,pr}));
const prime=p=>p>1&&(p&1)&&!sieve[p>>1];
let F=new Map([[3,null]]),peak=1,peakExact=1,ends=0,nonactual=0,maxDiff=0,sum=3,firstWide=null;
for(let j=0;j<N;j++){let G=new Map();function put(q,A){if(G.has(q)){if(G.get(q)===null)return;if(A!==null){for(let x of A)G.get(q).add(x);return;}}G.set(q,A===null?null:new Set(A));}function add(q,A){if(prime(q)){put(q,A);return;}let e=pow.get(q);if(e!==undefined&&(A===null||A.has(e)))put(q,[e]);}
for(let [p,A] of F){add(p+2*lo[j],A);if(lo[j]!==hi[j])add(p+2*hi[j],A);}
F=G;peak=Math.max(peak,F.size);let n=0;for(let A of F.values())n+=A===null?1:A.size;peakExact=Math.max(peakExact,n);

}
return {N,max,peak,peakExact,terminal:[...F].map(([p,A])=>[p,A===null?null:[...A]])};
}
const z=erased();
if(z.max!==164310829||z.peak!==2||z.peakExact!==2||
   JSON.stringify(z.terminal)!=="[[148948157,null]]")throw Error(JSON.stringify(z));
```
