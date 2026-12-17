# A same-offset two-cubic bank for characteristic 31 and all short-base primes

Combine the [all-characteristic 32-clock fixed menu](https://github.com/eliottcassidy2000/math/blob/f2caba244f9f9a33a848d2ef8a15634274c28249/research/fermat-lonely-runner-clock32-universal-fixed-cubic-all-characteristics.md) with the [characteristic-31 two-probe theorem](https://github.com/eliottcassidy2000/math/blob/42da54b3fe437b094653459f2860f1d9b31d4c64/research/gauss-lonely-runner-characteristic31-exact-two-cubic-menu.md). Taking the union would give three cubics. The same two actually work:

    clock 64: cubic offsets (1,3) and (4,12), with the singleton
    clock 64H: multiply BOTH pairs by H, H dyadic.

At 64 phases this is minimal on the stated set of characteristics, because p=31 needs two. At larger clocks the optimum in the class of such strided lifts remains two. The guarantee covers p=31 and every odd p with stable base clock at most 32. It does not cover p=193, whose obstruction applies to all two-cubic banks at clock 64.

## Exact common-menu intersection

Independently rerun the p=31 census at the root a satisfying a²=3a+1, a^32=−1. Use the degree-32 sign polynomial and the 155 translate classes of cubic. Matching the two 16-bit blocks by their field remainder yields all 2,231,808 singleton-zero words up to overall sign at a. At the same root, 9,756 of the 11,935 pairs pass. An unordered cubic pair passes at every primitive root precisely when every simultaneous odd-multiplier image of its marked pair passes at a: changing primitive root permutes sign addresses up to sign and scales both offset triples. This leaves 3,945 pairs, reproducing the cited census.

For the new intersection, take the eight known 32-clock universal cubic classes and double the offsets to a 64-clock probe. This works for every p with stable base ≤32 by the [strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md); that transfer needs equality of the Frobenius degree ratio, not just a comparison of marginal frequencies. Among the 3,945 pairs, **724** contain a doubled universal probe; **384** still do if that probe must be divisible by four in both offsets. The pair (1,3),(4,12) is the first in this latter class in the displayed canonical ordering. The counts concern these explicit sufficient menu families, not every possible cross-prime bank.

A secondary compression check: for any two fixed cubics the count of common bad masks at a, modulo overall sign, is divisible by 32. Physical translation preserves all three zeros. If a nontrivial shift t fixes a sign word up to overall sign, the even power 2^(5−v2(t)) of that shift would act as +1 but actually shifts by 32 mod 64 and acts as −1. So all translation orbits modulo overall sign have size 32. No independent contraction of the two bad-word marginals was used.

The following standalone JavaScript uses four 8-bit value tables, with field coordinates packed into two bytes (the sum in either byte is at most 120, so no packed carry occurs). It is independent of the published p=31 witness finder.

```js
function census(){
const p=31,mod=x=>(x%p+p)%p,R=[];let a=1,b=0;
for(let j=0;j<32;j++){R.push([a,b]);[a,b]=[b,mod(a+3*b)];}
if(a!=30||b)throw Error("order");
const A=R.reduce((s,v)=>mod(s+v[0]),0)*16%31,B=R.reduce((s,v)=>mod(s+v[1]),0)*16%31;
const T=Array.from({length:4},(_,i)=>{let L=new Uint16Array(256);for(let z=1;z<256;z++){const h=z&-z,[a,b]=R[8*i+31-Math.clz32(h)];const x=L[z^h];L[z]=mod((x&255)+a)+256*mod((x>>8)+b);}return L;});
const [t0,t1,t2,t3]=T;
let lower=Array.from({length:961},()=>[]);for(let x=0;x<65536;x+=2){const a=t0[x&255]+t1[x>>8];lower[mod(a&255)+31*mod(a>>8)].push(x);}
const P=[];function id(i,j,k){return 2**i+2**j+2**k;}for(let i=1;i<32;i++)for(let j=i+1;j<32;j++){
 const I=id(0,i,j);if(I<=id(0,j-i,32-i)&&I<=id(0,32-j,32+i-j))P.push([i,j]);}
if(P.length!==155)throw Error("classes");
const W=new Uint32Array(P.length**2), C=new Uint32Array(P.length**2),rot=new Int32Array(32),U=P.map(t=>t[0]),V=P.map(t=>t[1]),hits=[];
let left=155*154/2, words=0;
for(let y=0;y<65536;y++){const h=t2[y&255]+t3[y>>8],arr=lower[mod(A-(h&255))+31*mod(B-(h>>8))];
 for(const z of arr){const x=(y<<16)|z;words++;for(let i=1;i<32;i++)rot[i]=(x>>>i)|(~x<<(32-i));hits.length=0;
 for(let j=0;j<P.length;j++){const s=x^rot[U[j]]^rot[V[j]],e=t0[s&255]+t1[(s>>>8)&255]+t2[(s>>>16)&255]+t3[s>>>24];if((e&255)%31===A&&(e>>8)%31===B)hits.push(j);}
 for(let i=0;i<hits.length;i++)for(let j=i+1;j<hits.length;j++){const q=hits[i]*155+hits[j];if(!C[q]++){W[q]=x>>>0;left--;}}
 }}
const viable=[], hist={};for(let i=0;i<155;i++)for(let j=i+1;j<155;j++){let n=C[i*155+j];hist[n]=(hist[n]||0)+1;if(!n)viable.push([P[i],P[j]]);}
return {left,words,viable,hist};}
function combine(S){
const canon=(i,j)=>{const T=[0,i%32,j%32];return Math.min(...T.map(o=>T.reduce((s,k)=>s+2**((k-o+32)%32),0)));};
const P=new Map(), key=(a,b)=>a<b?a+":"+b:b+":"+a;
for(const [a,b] of S)P.set(key(canon(...a),canon(...b)),[a,b]);
const A=[...P.values()].filter(([a,b])=>{for(let u=1;u<32;u+=2)if(!P.has(key(canon(a[0]*u,a[1]*u),canon(b[0]*u,b[1]*u))))return false;return true;});
const T=[[1,7],[1,10],[2,5],[2,6],[2,8],[2,10],[2,12],[2,13]],D=new Set(T.map(([i,j])=>canon(2*i,2*j))),E=new Set([...[D][0]].filter(w=>!(w&0xeeeeeeee)));
const X=A.filter(x=>x.some(a=>D.has(canon(...a)))),Y=A.filter(x=>x.some(a=>E.has(canon(...a))));
return {roots:A.length,all:X.length,shared:Y.length,examples:Y.slice(0,15),T:[...E]};}
const C=census(), R=combine(C.viable);
if(C.words!==2231808||C.left!==9756||R.roots!==3945||R.all!==724||R.shared!==384)throw Error("census");
if(Object.keys(C.hist).some(x=>+x%32))throw Error("translation");
console.log(C.hist,R);
```

This is a continuous-runner *adjacent* modular statement, not an actual lonely time for a new family of speeds.
