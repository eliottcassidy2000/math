# A three-letter spatial recurrence screens short-period Rule 30 seam clocks

There are **no permanently odd Rule 30 cycles of temporal period at most 20 at any dyadic width at least eight**. There is, however, a new distinction at temporal period **15**: width **64** has a genuine 15-cycle of spatial rotation classes, but six of its temporal rows are odd and nine are even, so it never stays an admissible seam clock. Every period below 15 has no odd row at any dyadic width ≥8. This extends [Euclid's period-12 exhaustive result](https://github.com/eliottcassidy2000/math/commit/de415e7f108484d516d5ce7fb797b7001a4d7102) without bounding the spatial width. The method compresses the exact state space from 4^p to about 2.52138^p.

A separate direct enumeration of every tape at widths 8 and 16 finds **no permanently odd orbit of any temporal period** there. The longest consecutive odd runs are eight rows and twelve rows, attained by eight and 32 labeled starting words, respectively.

## Exchange time and space without evaluating a large light cone

Let p be a candidate temporal period. A spatial position now carries a *column* of p time bits, with T the one-step cyclic shift in the time-coordinate convention. Given adjacent columns (C,R), Rule 30 forces the column to their left:
```
L = TC XOR (C OR R).
```
The spatial map is (C,R)→(L,C). This is a deterministic finite graph independent of the spatial width. Its cycles give precisely the periodic spatial tapes fixed by p updates, up to spatial rotation; the cycle length is the least spatial period. Indeed adjacent columns in a spatial cycle overlap by definition, and at each time coordinate their recurrence is the literal local Rule 30 equation. Conversely any p-time periodic tape produces such an orbit. This uses the same local invertibility that underlies [rapid left expansivity](https://doi.org/10.1016/j.tcs.2022.113668), but the finite audit makes no claim about an unbounded temporal period.

Write a pair (L,C) instead as (C,U), where U=L XOR TC. Every recurrent pair is in the image, so U=C OR R and C⊆U coordinatewise. Each time position is one of only three symbols A=(0,0), B=(0,1), C=(1,1). The next pair in that encoding is
```
C' = U XOR TC,       U' = C' OR C.
```
Here the letter C used in the alphabet is distinct from the whole binary column.

## In fact the exact recurrent search region excludes AB and BCB

The image **within** this ternary alphabet consists exactly of cyclic words avoiding AB and BCB. To see this, seek the previous C-bit c at each position, and write c_- for its predecessor in time. For a current A the previous bit must be 0 with no restriction on c_-. For current B it must be 1 and requires c_-=1. For current C it may be 0 freely, or 1 if c_-=0. Thus AB and BCB cannot occur. Conversely, set the previous bits at A and B to 0 and 1. A run of C's ending just before B can be filled with zeros except a 1 at the last site; the only obstruction is a one-letter run following B, exactly BCB. Runs before A can all be zero. A word of all C's admits all zeros. This proves the claim including the cyclic seam.

The number of admissible words is the trace of the pth power of
```
[1 0 1]
[2 1 0]
[1 1 1]
```
whose states are “last was A or BC,” “last was B,” and “last was another C.” All cyclic words have exactly one consistent state path. The characteristic polynomial is (x−1)^3−(x−1)−2, giving exponential rate 2.52138… . The code ranks the allowed words by splitting them into two halves, checking just AB and BCB at the two splices, and using cumulative compatible-half counts. This allows compact two-bit traversal status with no table of length 4^p.

To read *all* p weight parities, XOR the time columns around a spatial cycle. An odd-weight tape on a dyadic ring must have full least period (otherwise it repeats an even number of times), so only dyadic spatial cycles of length ≥8 require the all-ones parity test. Retaining the full p-bit vector rather than just the starting parity is essential: the width-64 exception at period 15 would otherwise look like a permanently surviving clock.

## Exact extension and one literal witness

| p | admissible column states | spatial cycles | dyadic spatial cycles of width ≥8 |
|---:|---:|---:|---|
| 13 | 166,455 | 6 | none |
| 14 | 419,697 | 18 | none |
| 15 | 1,058,215 | 33 | fifteen of width 64; none remains odd |
| 16 | 2,668,161 | 31 | none |
| 17 | 6,727,447 | 25 | none |
| 18 | 16,962,449 | 20 | none |
| 19 | 42,768,775 | 12 | none |
| 20 | 107,836,321 | 41 | none |

The extension checks 178,607,520 admissible states. At p=20 the unrestricted two-column space would have (2^{40}) states. Periods through 12 are supplied by the earlier exact audit; p=12 was also independently checked with the compressed graph.

For p=15, one witness in ordinary left-to-right spatial order is the 64-bit word `405aee31ed3a776e` in hex, with leading zero bits retained. Its 15 row weights are
```
35, 28, 38, 29, 28, 39, 28, 31, 30, 28, 29, 36, 30, 34, 29.
```
The next row returns exactly to the initial word; its 15 rows occupy distinct spatial necklaces. The fifteen width-64 spatial cycles in the column graph are exactly these necklaces. No permanently odd torus of shorter temporal width is inferred merely from random survival statistics.

## Replay

```js

function compressed(p){
 const a=p>>1,b=p-a,Q=3**a,M=2**p-1;
 function tab(k){
  const N=3**k,E=3**(k-2),C=new Uint32Array(N),U=new Uint32Array(N),I=new Uint8Array(N),D=[];
  for(let x=0;x<N;x++){
   if(x){const y=(x/3)|0,j=x-3*y;C[x]=(C[y]<<1)|(j===2);U[x]=(U[y]<<1)|(j!==0);}
   let ok=true,v=x,h=-1,j=-1;
   for(let i=0;i<k;i++){const t=v%3;if((j===0&&t===1)||(h===1&&j===2&&t===1)){ok=false;break;}h=j;j=t;v=(v/3)|0;}
   if(ok)D.push(x);I[x]=(x%9)+9*((x/E)|0);
  }
  return {N,C,U,I,D};
 }
 const A=tab(a),B=tab(b),P=[],L=[];
 const sig=Array.from({length:81},(_,i)=>[i%3,((i/3)|0)%3,((i/9)|0)%3,((i/27)|0)%3]);
 function ok(u,v){
  const h=u[2],j=u[3],k=v[0],l=v[1];
  return !(j===0&&k===1||h===1&&j===2&&k===1||j===1&&k===2&&l===1);
 }
 for(const si of new Set(A.D.map(x=>A.I[x]))){
  const t=new Uint32Array(B.N),l=[];for(const y of B.D)if(ok(sig[si],sig[B.I[y]])&&ok(sig[B.I[y]],sig[si])){t[y]=1;l.push(y);}
  let z=0;for(let j=0;j<B.N;j++){const c=z;z+=t[j];t[j]=c;}
  P[si]=t;L[si]=l;
 }
 const Base=new Uint32Array(A.N);let W=0;
 for(const x of A.D){Base[x]=W;W+=L[A.I[x]].length;}
 if(W>=2**32)throw Error('index overflow');
 const S=new Float64Array(2**p),powers=Array.from({length:p},(_,j)=>3**j);
 for(let x=1;x<=M;x++){const j=x&-x;S[x]=S[x^j]+powers[31-Math.clz32(j)];}
 const V=new Uint8Array(Math.ceil(W/4));
 function f(x){
  const j=(x/Q)|0,k=x-j*Q,C=A.C[k]|(B.C[j]<<a),U=A.U[k]|(B.U[j]<<a);
  const c=U^(((C<<1)&M)|(C>>>(p-1)));return S[c]+S[c|C];
 }
 function id(x){const j=(x/Q)|0,k=x-j*Q;return Base[k]+P[A.I[k]][j];}
 const spec={},dyadic=[],odd=[];
 for(const k of A.D){
  let i=Base[k];
  for(const j of L[A.I[k]]){
   const g=i++;if((V[g>>>2]>>>((g&3)<<1))&3)continue;
   const x0=k+Q*j;
   let x=x0,v=g;
   while(true){const u=v>>>2,h=(v&3)<<1,z=V[u];if((z>>>h)&3)break;V[u]=z|(1<<h);x=f(x);v=id(x);}
   if(((V[v>>>2]>>>((v&3)<<1))&3)===1){
    let y=x,d=0,Z=0;
    do{const j=(y/Q)|0,k=y-j*Q;Z^=A.C[k]|(B.C[j]<<a);y=f(y);d++;}while(y!==x);
    spec[d]=(spec[d]||0)+1;
    if((d&(d-1))===0){
     dyadic.push(d);
     if(d>=8)odd.push({d,Z,all:Z===M});
    }
   }
   x=x0;v=g;while(true){const u=v>>>2,h=(v&3)<<1,z=V[u];if(((z>>>h)&3)!==1)break;V[u]=z^(3<<h);x=f(x);v=id(x);}
  }
 }
 return {p,W,spec,dyadic,odd};
}

const W=[166455,419697,1058215,2668161,6727447,16962449,42768775,107836321];
const total=[6,18,33,31,25,20,12,41];
for(let p=13;p<=20;p++){
 const X=compressed(p),j=p-13;
 if(X.W!==W[j]||Object.values(X.spec).reduce((a,b)=>a+b,0)!==total[j]||
    X.odd.length!==(p===15?15:0)||X.odd.some(x=>x.all||x.d!==64))throw Error(JSON.stringify(X));
 console.log(X);
}
const w="0100000001011010111011100011000111101101001110100111011101101110";
let x=[...w].map(Number),sizes=[],R=new Set;
for(let t=0;t<15;t++){
 const y=x.join("");R.add(Array.from({length:64},(_,i)=>y.slice(i)+y.slice(0,i)).sort()[0]);
 sizes.push(x.reduce((a,b)=>a+b,0));x=x.map((b,i)=>x[(i+63)%64]^(b|x[(i+1)%64]));
}
if(x.join("")!==w||R.size!==15||sizes.join()!=="35,28,38,29,28,39,28,31,30,28,29,36,30,34,29")throw Error('literal');

function width(n){
 const N=2**n,M=N-1;
 function f(x){return ((x<<1&M)|(x>>>(n-1)))^(x|(x>>>1)|((x&1)<<(n-1)));}
 function pop(x){let n=0;while(x){n++;x&=x-1;}return n;}
 const v=new Int16Array(N);v.fill(-1);
 const seen=new Uint8Array(N);
 let top=0,nb=0,first=[],hist=[],cycles=[],all=[];
 for(let i=0;i<N;i++){
  if(!seen[i]){
   let j=i,path=[];
   while(!seen[j]){seen[j]=1;path.push(j);j=f(j);}
   if(seen[j]===1){
    const c=path.slice(path.indexOf(j));cycles.push({per:c.length,odd:c.filter(s=>pop(s)%2).length,c:c[0].toString(16)});
   }
   path.forEach(x=>seen[x]=2);
  }
  if(v[i]!==-1)continue;
  if(!(pop(i)%2)){v[i]=0;continue;}
  let j=i,path=[],on=new Set();
  while(v[j]===-1&&pop(j)%2&&!on.has(j)){path.push(j);on.add(j);j=f(j);}
  let r;if(v[j]>=0)r=v[j];else if(on.has(j)){r=32000;all.push(j);}else{v[j]=0;r=0;}
  while(path.length)v[path.pop()]=r===32000?r:++r;
 }
 for(let i=0;i<N;i++)if(v[i]>0&&v[i]!==32000){
  hist[v[i]]=(hist[v[i]]||0)+1;
  if(v[i]>top){top=v[i];nb=0;first=[];}
  if(v[i]===top){nb++;if(first.length<10)first.push(i.toString(16));}
 }
 return {n,top,nb,first,hist:[...hist.slice(1)],permanent:all.length,cycles:cycles.sort((a,b)=>a.per-b.per)};
}

for(const n of [8,16]){
 const z=width(n);
 if(z.permanent||z.top!==(n===8?8:12)||z.nb!==(n===8?8:32))throw Error(JSON.stringify(z));
 console.log(z);
}

```
