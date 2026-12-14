# A three-phase Hamming cut closes the retained-XOR repair gap

Keep the original ten large-prime Fermat slots and the unique [quotient XOR pair](https://github.com/eliottcassidy2000/abstract-structures/blob/3ad247e201d3fb95b5e9ccfb8a68be5e6c08d65a/abstract-concepts/fermat-phase-quotient/two-appended-xor-slots.md) 133547 and 135026. Use distinct added physical slots, read once, without any small-prime answers.

**Exactly six further slots** are necessary and sufficient to recover the whole quotient, and also all 64 large-prime phases, with two wrong replies. The full-phase witness is **123418, 33985, 248921, 33267, 80555, 168075**. This closes the [5–6 and 5–7 brackets](https://github.com/eliottcassidy2000/abstract-structures/blob/3ae3348d41320b8c3e52dc72c0b4064c07dac297/abstract-concepts/fermat-phase-quotient/retain-xor-two-error-whole-quotient-lower.md). The single designated parity bit is different and still needs only [four further slots](https://github.com/eliottcassidy2000/math/blob/d886ac40ddadbddd5facf97b89180058d81d87af/research/fermat_phase_preserve_xor_exact_two_error_and_census_20261214.md). This is a phase-recovery benchmark, not a primality test.

## One binary query pays at most two sides of a triangle

Use the three local phases **16, 29, 34**. Their canonical quotients are distinct, and their pair distances in the retained twelve slots are
```
d(16,34)=1,   d(29,34)=1,   d(16,29)=2 .
```
Every binary column restricted to three sites is either constant, contributing zero to the sum of the three distances, or isolates one site, contributing exactly two. With s wrong replies, every cross-quotient distance must reach at least 2s+1 so that two opposite decoding balls cannot intersect. But m additions can raise the displayed total of four to at most 4+2m. Hence
```
4+2m ≥ 3(2s+1),  i.e.  m ≥ 3s.
```
In particular five additions cannot correct two wrong replies. This holds for **any** appended binary tests, not just the physical large-prime bank. It explains the previous pairwise mask obstruction at once: any raw slot splitting both distance-one pairs has the same bit at phases 16 and 29, so *every such slot* misses that named distance-two pair. There is no need for a pairwise mask census to obtain the stronger lower bound.

At equality m=3s all added columns must be nonconstant on this triple. If x,y,z count columns isolating 16,29,34 respectively, the only possibilities are (s,s,s), (s−1,s,s+1), or (s,s−1,s+1). Indeed the two distance-one pairs force x,y≤s while the distance-two pair forces z≤s+1. The six-slot witness has (x,y,z)=(1,2,3). For one wrong reply the same bound is tight: the [three-slot full-phase witness without the retained pair](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e) still works when the retained pair is also present.

## Exact distance check

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");




const force=[133547,135026],extra=[123418,33985,248921,33267,80555,168075];
const P=words(274177,128,64,force),V=words(274177,128,64,[...force,...extra]);
const D=(X,i,j)=>pop(w2[i]^w2[j])+pop(X[i]^X[j]);
if([D(P,16,34),D(P,29,34),D(P,16,29)].join()!=="1,1,2")throw Error("cut certificate");
if(new Set([...B,...force,...extra]).size!==18)throw Error("repeated slot");
let m=99,certs=0;
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 const z=D(V,i,j);m=Math.min(m,z);if(z===5)certs++;
}
if(m!==5||certs!==86)throw Error("distance certificate");
```

## Archive draws

* [Eisenstein source charges](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/05-knowledge/results/root_eisenstein_first_arrival_20261018j.md): three cyclic coordinates keep a hard shared budget that is invisible in a single projection. Here the invariant is the sum of the three edge distances.
* [Moore matching rows and binary cuts](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/05-knowledge/results/chanpak_midpoint61_latin_20261125/LATIN-CYCLES.md): a binary labeling necessarily leaves a local incidence monochromatic. Here every query leaves one triangle side uncut.
* [Quaternion operation triangles](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/05-knowledge/results/nemenyi_operation_triangle_quaternion_rank_one_fermat_returns_20261211.md): the three visible positions cannot choose their pair states independently. This is the elementary binary analogue: two cuts determine the third.

The higher-error challenge is constructive: the cut lower bound applies to every s, but a physical bank need not attain every balanced category profile.
