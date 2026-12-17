# Three fixed cubics suffice in all 209 split prime fields below 65,536

In the 64-phase antiperiodic sign model, the fixed translate offsets **(1,2), (1,6), (3,14)** work at every primitive 64th root in every prime field with p≡1 mod 64 and p<65,536. There are 209 such fields. The claim means that whenever the singleton vanishes at a root, at least one of the three cubics is nonzero at that same root, for every sign mask. Three is minimum for these fields jointly by the [fixed two-pattern obstruction at 193](https://github.com/eliottcassidy2000/math/blob/18deef86b9a8c81c175170257baea5033d45720b/research/lonely-runner-64-phase-no-fixed-two-cubic-bank.md).

The [old three-field bank](https://github.com/eliottcassidy2000/abstract-structures/blob/130a19da8d62e98012a9c126c9c5176136f69350/research/lonely-runner-64-phase-three-cubics-f193-all-roots.md) used (1,2), (1,4), (3,22). It [fails at 7,937 and 48,449](https://github.com/eliottcassidy2000/math/blob/4f03a0c5b1cd13246f8e79ddbda0f521d24c4ad8/research/hardy-lonely-runner-64-phase-first-two-cubic-field-obstructions.md). Keeping the pair (1,2), (1,4) and changing only the third cannot solve even the four-field problem including 7,937. The new bank changes the second pattern as well. This does not assert repair in all characteristics, with non-split roots, or in the continuous Lonely Runner problem.

## Replay

The check enumerates every singleton-zero mask at a single root of each field by two 16-bit tables and keeps one translated representative as in the original three-field proof. The arrays of transformed pattern offsets account for every primitive root. Straight trial division over the progression enumerates the fields; no heuristic primality or field data is needed.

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
const B=[[1,2],[1,6],[3,14]];
let seen=0;
for(let p=65;p<65536;p+=64)if(isPrime(p)){
  const r=search(p,B);
  if(r.fail.length)throw Error(JSON.stringify(r));
  seen++;
}
if(seen!==209)throw Error("field count");
```
