# Cap-29 held-out wheel test and a certified eleven-prime tuple with fourteen extras

The [four-target cap-29 comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/96f5d33672a3f272e0867521b532e6ef6dba5f43/abstract-concepts/gilbreath-shift-thirty-common-near-miss-minimax-wheel.md) selected different wheels for minimum worst and minimum total. I held out the next seven prime-interior lists from the [eleven-hit exact census](https://github.com/eliottcassidy2000/math/blob/89f419a0c882e5d4caf69bb517000101aef7e62f/research/gilbreath-shift-thirty-exact-eleven-twelve-endpoint-scan-300-billion.md), then reoptimized on all eleven lists and also added the [reported high-start ten-target mask](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md). The latter is used as a named target set, not as a certified count of ten primes.

**Exact new scan receipt:** the minimum-total wheel on all twelve target lists produces an eleven-endpoint tuple at **595,253,141,704,873**, index 92,006 in the progression start 2,546,385,493 mod 6,469,693,230. All eleven endpoints pass exhaustive prime trial division. There are **fourteen** extra primes before endpoint 670, at offsets
```
28,108,156,168,210,214,234,478,486,498,556,634,640,660.
```
Offsets 688 and 708 are also prime; the optional twelfth endpoint at 730 has divisor 48,673. All other even offsets through 730 are composite. Thus there are sixteen extras before 730. This is **not** a consecutive packet and does not beat the ten-target high-start near miss.

## Held-out test and new scan

All 820,800 endpoint-compatible odd cap-29 classes were checked. The table gives (maximum, total) targets **left**, not covered. A slot present in two lists is counted twice. The 11-list column combines the first four and held-out seven; the 12th column shows the ten-target mask separately.

| Wheel residue | First four | Held-out seven | All eleven | High-start mask | Live sites in actual 11-mark window |
|---:|---:|---:|---:|---:|---:|
| 5,428,323,223 (published four-list minimax) | (12,47) | (21,100) | (21,147) | 7 | 95 |
| 4,535,951,743 (other four-list minimax with equal total) | (12,47) | (21,97) | (21,144) | 7 | 95 |
| 5,590,947,013 (four-list minimum-total) | (16,43) | (16,86) | (16,129) | 2 | 93 |
| 6,458,298,169 (11- or 12-list minimax, break ties by total) | (14,52) | (14,74) | (14,126) | 9 | 88 |
| 3,558,090,859 (11-list minimum-total) | (15,50) | (13,74) | (15,124) | 9 | 88 |
| 2,546,385,493 (12-list minimum-total) | (18,48) | (15,78) | (18,126) | 2 | 94 |

Minimizing worst-case on the first four did **worse** than minimizing total there when evaluated on the held-out seven. This is a comparison of two finite scoring rules, not statistical evidence that one will usually find prime packets. I separately scanned indices 1 through 8 million of each of the last three rows. The endpoint screens through prime 10,000 left 211, 186, and 207 starts respectively. Base-two strong checks deterministically exclude all but one (a failed check proves compositeness); the remaining start is the one certified above. The progressions are disjoint. No statement is made about unscreened progressions.

## Exact replay

1. Recompute all eleven target masks by direct trial division, add the reported ten-site mask, exhaust the CRT classes.
```js
const H=[0,30,62,99,137,167,215,245,275,305,335],P=[3,5,7,11,13,17,19,23,29], X=[476684419,2076675049,12358070173,13768675369,34457342473,36045725983,80826121279,136206964909,152444302333,237069151873,282895404079];
const mod=(n,p)=>((n%p)+p)%p;
function prime(n){if(n%2===0)return n===2;if(n<2)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
const T=X.map(s=>{if(H.some(x=>!prime(s+2*x)))throw Error("tuple");return Array.from({length:334},(_,j)=>j+1).filter(x=>!H.includes(x)&&prime(s+2*x));});
T.push([32,95,161,191,236,242,285,294,312,324]);
const opts=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>H.every(h=>h%p!==r)).map(r=>[r,T.map(A=>A.reduce((m,x,i)=>m|(x%p===r?1<<i:0),0))]));
const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24};
const group=[T.map((_,i)=>i).slice(0,4),T.map((_,i)=>i).slice(4,11),T.map((_,i)=>i).slice(0,11),T.map((_,i)=>i)];
const B=group.map(()=>[{obj:Infinity}, {obj:Infinity}]);
function record(w,r){
  const score=group.map(A=>[Math.max(...A.map(i=>w[i])), A.reduce((s,i)=>s+w[i],0)]);
  for(let i=0;i<group.length;i++)for(let j=0;j<2;j++){
     const v=score[i][j],u=score[i][1-j], b=B[i][j];
     if(v<b.obj||v===b.obj&&u<b.other) B[i][j]={obj:v,other:u,count:1,w,r,score};
     else if(v===b.obj&&u===b.other){b.count++;if(r<b.r)Object.assign(b,{w,r,score});}
  }
}
let count=0,live=T.map(x=>[2**x.length-1]), masks=Array.from({length:P.length+1},()=>Array(T.length));
masks[0]=live.flat();const V=Array(T.length);
function walk(i,r,M) {
 if(i===P.length){++count;for(let j=0;j<T.length;j++)V[j]=pc(masks[i][j]);record(V.slice(),r);return;}
 const p=P[i], mm=M%p;let inv=1;while(inv*mm%p!==1)++inv;
 for(const [s,C] of opts[i]){
   for(let j=0;j<T.length;j++)masks[i+1][j]=masks[i][j]&~C[j];
   walk(i+1,r+M*mod((-2*s-r)*inv,p),M*p);
 }
}
walk(0,1,2);

if(count!==820800||B[2][0].r!==6458298169||B[2][1].r!==3558090859||B[3][1].r!==2546385493)throw Error("frontier");
console.log(B);
```

2. Scan the three progressions using mandatory small-prime and base-two tests. Only a passed test is probabilistic; the final exact replay does not rely on it.
```js

const W=6469693230n, K=8000000, E=[0,60,124,198,274,334,430,490,550,610,670];
const ps=[];for(let p=2;p<=10000;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const inv=(a,p)=>{let x=1;while(x*a%p!==1)++x;return x;};
function modpow(a,k,n){let u=1n;while(k){if(k&1n)u=u*a%n;a=a*a%n;k>>=1n;}return u;}
function strong(n,a){
 let d=n-1n,j=0;while(!(d&1n)){d>>=1n;++j;}
 let x=modpow(a,d,n);if(x===1n||x===n-1n)return true;
 while(--j){x=x*x%n;if(x===n-1n)return true;}
 return false;
}
for(const r of [6458298169,3558090859,2546385493]){
 const out=new Uint8Array(K+1);out[0]=1;
 for(const p of ps){
   const w=Number(W%BigInt(p));if(!w)continue;
   const a=inv(w,p);
   const S=new Set(E.map(e=>((p-(r+e)%p)*a)%p));
   for(const s of S)for(let i=s;i<=K;i+=p)out[i]=1;
 }
 const C=Array(E.length+1).fill(0), hits=[];
 for(let i=1;i<=K;i++)if(!out[i]){
   const N=BigInt(r)+BigInt(i)*W;++C[0];
   let j=0;for(const e of E){if(!strong(N+BigInt(e),2n))break;++j;++C[j];}
   if(j===E.length)hits.push(String(N));
 }
 console.log(JSON.stringify({r,K,C,hits}));
}
```

3. Certify every even offset up to 730 by trial division through a shared prime table. Odd offsets from an odd start give even composites. The trial bound exceeds the square root of every number in the window.
```js

const N=595253141704873n,E=[0,60,124,198,274,334,430,490,550,610,670,730], L=Math.ceil(Math.sqrt(Number(N)+730));
const m=new Uint8Array(L+1),P=[];
for(let p=2;p<=L;p++)if(!m[p]){P.push(BigInt(p));for(let j=p*p;j<=L;j+=p)m[j]=1;}
function f(x){for(const p of P){if(p*p>x)return 0n;if(x%p===0n)return p;}return 0n;}
const extra=[], marks=[], comps=[];
for(let e=0;e<=730;e+=2){const d=f(N+BigInt(e));if(E.includes(e))marks.push([e,String(d)]);else if(!d)extra.push(e);else comps.push([e,String(d)]);}
if(marks.slice(0,11).some(([,d])=>d!=="0")||marks[11][1]!=="48673"||extra.join()!=="28,108,156,168,210,214,234,478,486,498,556,634,640,660,688,708"||comps.length!==338)throw Error("tuple");
console.log({L,primeDivisorsTested:P.length,marks,extra});
```
