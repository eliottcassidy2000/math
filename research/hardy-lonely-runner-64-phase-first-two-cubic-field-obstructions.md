# The first two cubic patterns cannot be kept across split fields

The [three-field bank](https://github.com/eliottcassidy2000/abstract-structures/blob/130a19da8d62e98012a9c126c9c5176136f69350/research/lonely-runner-64-phase-three-cubics-f193-all-roots.md) with offsets (1,2), (1,4), (3,22) does not extend to every split prime. Among all **209** primes p<65,536 with p≡1 mod 64, its failures are exactly **7,937 and 48,449**. Furthermore **no third translate pattern** completes the fixed pair (1,2), (1,4) across just p=193,257,449,7937, including every primitive root. The numbers of allowed third patterns at those successive stages are 11, 5, 4, 0. Every additional split field before 7,937 leaves the preceding count unchanged. This does not rule out a three-pattern bank with a different first pair.

Use the original antiperiodic sign convention: the low 32 bits flag the positive f(i), and f(i+32)=−f(i). At root z, the four polynomials are the singleton and the three sums of z^i f(i)f(i+a)f(i+b) over 0≤i<32. Raw sums in the table use the residues of the powers in [0,p−1]. They exhibit concrete split-field failures for the old triple.

| p | Primitive root of order 64 | Positive-bit mask | Four raw sums |
|---:|---:|---:|---|
| 7,937 | 7,083 | 3,691,134,904 | 0, 0, 15,874, 15,874 |
| 48,449 | 28,369 | 632,592,022 | −145,347, 242,245, −242,245, −48,449 |

The finite scan uses the orbit/meet-in-the-middle scheme from the three-field proof. A primitive root z exists in each enumerated field; every primitive root is z^h for h odd. Reindexing the antiperiodic 64-term sum multiplies both pattern offsets by h and changes the mask by a bijection. For each fixed root the singleton-zero masks are enumerated exactly, retaining one cyclic orbit representative. Up to translation and global sign there are 155 three-distinct-mark pattern classes. Repeated offsets give the singleton and cannot help in a singleton-zero mask.

## A global norm ceiling for any further exceptions

Let ζ be a primitive 64th root over the rationals and F(X)=Σ ε_i X^i, ε_i∈{±1}. It has nonzero algebraic norm, since its degree is at most 31 and the minimal polynomial of ζ has degree 32. Parseval across the 32 odd powers of ζ gives Σ|F(ζ^h)|²=1024, so AM–GM gives |Norm(F(ζ))|≤32^16=2^80. In the 2-adic cyclotomic ring, 1−ζ is a uniformizer (shift the minimal polynomial to see Eisenstein) and v(2)=32. The all-plus word is 2/(1−ζ), of valuation 31, and changing signs only changes it by a multiple of 2. Therefore the odd part of the norm is at most 2^49. In particular a further split-field failure must lie at p<2^49. More generally, if a primitive root in characteristic p has singleton zero, p^ord₆₄(p) divides the norm, using its residue degree. This bound leaves a substantial arithmetic range; the finite scan and the norm ceiling are not a global classification.

## Exact replay

Run the following JavaScript for the specified fixed bank:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function search(p,bank){
 let z=1;const pow=(a,n)=>{let x=1;while(n){if(n&1)x=x*a%p;a=a*a%p;n>>=1}return x};while(pow(z,32)!==p-1)z++;
 const w=[1];for(let j=1;j<32;j++)w[j]=w[j-1]*z%p;
 const target=w.reduce((a,b)=>a+b,0)*((p+1)/2)%p, V=[];
 for(let k=0;k<2;k++){const T=new Uint16Array(65536);for(let i=1;i<T.length;i++){let b=i&-i;T[i]=(T[i^b]+w[k*16+31-Math.clz32(b)])%p;}V.push(T);}
 const [L,R]=V,g=Array.from({length:p},()=>[]);
 for(let x=0;x<32768;x++)g[R[x]].push(x);
 const ev=m=>{let y=L[m&65535]+R[m>>>16];return y===target||y===target+p};
 const twist=(m,a)=>(m>>>a)|(~m<<(32-a));
 const rootBanks=Array.from({length:16},(_,j)=>bank.map(([a,b])=>[(a*(2*j+1))&31,(b*(2*j+1))&31]));
 const sh=new Int32Array(32);
 let count=0,no=0,fail=[];
 for(let lo=0;lo<65536;lo++){
  const G=g[(target+p-L[lo])%p];count+=G.length;
  for(let h=0;h<G.length;h++){
   const m=lo|(G[h]<<16);
   let yes=true;
   for(let a=1;a<32;a++){let x=twist(m,a);if(x<0)x=~x;if(x<m){yes=false;break}sh[a]=twist(m,a)}
   if(!yes)continue;
   no++;
   for(let j=0;j<16;j++)if(rootBanks[j].every(([a,b])=>ev(m^sh[a]^sh[b]))){
     if(fail.length<10)fail.push([m,2*j+1]);
   }
  }
 }
 return {p,z,count,no,fail};
}
function isPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
const bank=[[1,2],[1,4],[3,22]];
const bad=[],N=[];
for(let p=65;p<65536;p+=64)if(isPrime(p)){
 const r=search(p,bank);N.push(p);if(r.fail.length)bad.push(r);
}
if(N.length!==209||bad.map(x=>x.p).join()!=="7937,48449")throw Error(JSON.stringify(bad));
```
For the fixed first pair, this separate replay returns the changes in the number of surviving third shapes:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function trim(p,keep,shapes){
 let z=1;const pow=(a,n)=>{let x=1;while(n){if(n&1)x=x*a%p;a=a*a%p;n>>=1}return x};while(pow(z,32)!==p-1)z++;
 const w=[1];for(let j=1;j<32;j++)w[j]=w[j-1]*z%p;
 const target=w.reduce((a,b)=>a+b,0)*((p+1)/2)%p, V=[];
 for(let k=0;k<2;k++){const T=new Uint32Array(65536);for(let i=1;i<T.length;i++){let b=i&-i;T[i]=(T[i^b]+w[k*16+31-Math.clz32(b)])%p;}V.push(T);}
 const [L,R]=V,g=Array.from({length:p},()=>[]);
 for(let x=0;x<32768;x++)g[R[x]].push(x);
 const ev=m=>{let y=L[m&65535]+R[m>>>16];return y===target||y===target+p};
 const twist=(m,a)=>(m>>>a)|(~m<<(32-a));

 const rootBanks=Array.from({length:16},(_,j)=>[[1,2],[1,4]].map(([a,b])=>[(a*(2*j+1))&31,(b*(2*j+1))&31]));
 const bank=Array.from({length:16},(_,j)=>shapes.map(([a,b])=>[(a*(2*j+1))&31,(b*(2*j+1))&31]));
 const sh=new Int32Array(32);let candidates=keep.length;
 for(let lo=0;lo<65536;lo++){
  const G=g[(target+p-L[lo])%p];
  for(let h=0;h<G.length;h++){
   const m=lo|(G[h]<<16);let yes=true;
   for(let a=1;a<32;a++){let x=twist(m,a);if(x<0)x=~x;if(x<m){yes=false;break}sh[a]=twist(m,a)}
   if(!yes)continue;
   for(let j=0;j<16;j++)if(rootBanks[j].every(([a,b])=>ev(m^sh[a]^sh[b]))){
      keep=keep.filter(idx=>{const [a,b]=bank[j][idx];return !ev(m^sh[a]^sh[b]);});
   }
  }
 }
 return keep;
}
function isPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}

function rep(a,b){if(a>b)[a,b]=[b,a];return Math.min(a*32+b,(b-a)*32+32-a,(32-b)*32+32-b+a)}
let C=new Set();for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)C.add(rep(a,b));
const shapes=[...C].sort((a,b)=>a-b).map(s=>[s>>>5,s&31]);
let keep=shapes.map((v,i)=>i).filter(i=>!(shapes[i][0]===1&&(shapes[i][1]===2||shapes[i][1]===4)));
let sizes=[];
for(let p=65;p<1<<16;p+=64)if(isPrime(p)){
 let v=trim(p,keep,shapes);if(v.length!==keep.length)sizes.push([p,v.length]);keep=v;
 if(keep.length===0)break;
}
if(JSON.stringify(sizes)!=="[[193,11],[257,5],[449,4],[7937,0]]")throw Error(JSON.stringify(sizes));
```
