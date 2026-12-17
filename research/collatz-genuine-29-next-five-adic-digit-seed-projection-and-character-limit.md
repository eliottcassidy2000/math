# The seed mod 8191 retains the next 5-adic digit, but one character cannot read it

Use the genuine 29-step ray [with shift 494 modulo 24576](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md). [Ramanujan's comparison](https://github.com/eliottcassidy2000/math/blob/12814ba81209aae40648a0b569d79d4db3c6051a/research/ramanujan-collatz-29-word-five-phase-visibility-two-primes.md) proves that a full signed Pell point mod 8191 fixes the next 5-adic phase on this ray. The **ordinary Collatz seed modulo 8191 already suffices**: it has 195 distinct residues, each determining the next digit of c/5, where c=X/32768 is the chord root. The low digit is 4; the next digit is 0, 1, or 3 on 78, 78, or 39 addresses respectively. The same assignment holds separately on each cooling class: doubling the marked step preserves this orbit, which has odd length.

However no translated Legendre read χ(n+s) at 8191 recognizes any one of these three next-digit values exactly, even with an arbitrary decoder on the three reports −1,0,+1. Exhausting shifts on the 195 distinct input residues gives best possible error counts **71, 74, 38** for digit equals 0, 1, or 3 respectively. The last minimum is achieved at shift +40. These are finite orbit-address counts, not an integer density.

## Replay

The marked Pell orbit modulo 125·8191 has 975 states. The seed projection has 195 distinct residues with no conflicting next digits. Direct reduction gives n ≡ 7729 X² + 7141 mod 8191, so taking the square of the first coordinate does not introduce cross-digit collisions. At 5, c/5 ≡ (X/5)·7 mod 25 because 32768⁻¹≡7 mod 25. The canonical representative and fundamental unit are reduced from the continued-fraction receipts in the [corrected character comparison](https://github.com/eliottcassidy2000/math/blob/900651295407af7ccaae600691ef85b5993e3151/research/collatz-cooling-characters-65537-and-8191-robust-joint-read.md) and [unit-order proof](https://github.com/eliottcassidy2000/math/blob/12814ba81209aae40648a0b569d79d4db3c6051a/research/ramanujan-collatz-29-word-five-phase-visibility-two-primes.md), respectively. Take the shared marked exponent before projecting either read.

For a fixed shift and target digit, group the residues by the ternary character report. In each bucket an optimal decoder predicts whichever of target and nontarget occurs more often. The error count is the sum of the three minority counts. The test does not assert that a bank of shifted characters fails.

```js
const p=8191n,M=125n*p,K=20945872230n,D=K/6n;
const mod=(x,m)=>(x%m+m)%m;
function mul([x,y],[a,b],m){return [mod(x*a+K*y*b,m),mod(x*b+y*a,m)];}
function power(w,k,m){let a=[1n,0n];for(;k;k>>=1n,w=mul(w,w,m))if(k&1n)a=mul(a,w,m);return a;}
const U=[383591n,374256n],R=[308485n,845760n];
const inv=x=>power([mod(x,p),0n],p-2n,p)[0];
const I=inv(32768n),J=inv(D);
function orbit(step){
 const stride=power(U,step,M),W=mul(R,power(U,494n,M),M),map=new Map();
 const C=[0,0,0,0,0];let w=W,i=0;
 do{
  const X=w[0];if(X%5n)throw Error("no factor 5");
  const c=mod(X*I,p),r=Number(mod((1n<<20n)*(4n*c*c+5n)*J-1n,p));
  const d=mod((X/5n)*7n,25n);
  if(d%5n!==4n)throw Error("sign "+d+" "+w);
  const v=Number(d/5n);
  if(map.has(r)&&map.get(r)!==v)throw Error("collision");
  map.set(r,v);C[v]++;w=mul(w,stride,M);i++;
  if(i>10000)throw Error("no period");
 }while(w.join()!==W.join());
 if(map.size!==195||i!==975||C.join()!=="390,390,0,195,0")throw Error("phase counts "+i+" "+C);
 return map;
}
const map=orbit(24576n);
if([...orbit(49152n)].some(([x,d])=>map.get(x)!==d))throw Error("cooling");
const P=Number(p),chi=new Int8Array(P).fill(-1);chi[0]=0;for(let u=1;u<P;u++)chi[u*u%P]=1;
const best=Array.from({length:5},()=>[Infinity,-1]);
for(let s=0;s<P;s++){
 const B=Array.from({length:5},()=>[0,0,0]),T=[0,0,0];
 for(const [x,v] of map){const c=chi[(x+s)%P]+1;B[v][c]++;T[c]++;}
 for(const v of [0,1,3]){
   const e=B[v].reduce((a,b,i)=>a+Math.min(b,T[i]-b),0);
   if(e<best[v][0])best[v]=[e,s];
 }
}
if([0,1,3].map(v=>best[v].join(":")).join()!=="71:4075,74:13,38:40")throw Error("character minimum "+best);
```
