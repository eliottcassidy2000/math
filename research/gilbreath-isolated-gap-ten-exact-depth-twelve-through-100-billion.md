# Isolated gap ten: exact reset depth 12 through 10¹¹

For consecutive-prime windows above 7 with endpoint at most 10¹¹, gaps at most ten, and at most one ten in each 13-gap cone, **the twelfth half-gap difference row is binary**. Further folds are exactly Pascal XOR. Depth 11 is not always binary: [Hardy's witness](https://github.com/eliottcassidy2000/math/blob/a4b92b117893d177287b97046bc9322958db3882/research/hardy-isolated-gap-ten-twelve-fold-reset-through-billion.md) from 1,225,061 to 1,225,127 has apex 2, and the same source handles all endpoints through 10⁹. The new range is 10⁹ < endpoint ≤ 10¹¹.

A cone with no ten is already binary by the [cap-eight theorem](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md). Of the length-13 half-gap words with exactly one 5, exactly **74** have nonbinary apex and pass all prime moduli; only odd primes through 13 need testing since there are fourteen marked positions. The full odd-prime CRT through 23 gives 116,932 shape/residue pairs modulo 223,092,870. Iterate them in the endpoint interval, then apply the remaining primes through 1999. Exactly 277 of the 51,889,826 initial shape/start pairs survive those wheels. Each has a marked entry that fails the base-two strong prime test. Only *failure* is used, which proves compositeness without treating any probable-prime pass as a primality certificate. Thus no all-prime tuple survives the new range and there is no need to test omitted offsets there.

## Standalone replay

```js
const Q=[3,5,7,11,13], mask=Q.map(p=>(1<<p)-1), O=[], tmp=[0];
function visit(m,z,u,prev){
 if(tmp.length===14){
  if(u&&prev[12]>1)O.push(tmp.map(x=>2*x));return;
 }
 for(let g=1;g<=(u?4:5);g++){
  const sum=z+g,nm=m.map((x,i)=>x|(1<<(sum%Q[i])));
  if(nm.some((x,i)=>x===mask[i]))continue;
  const next=[g];for(let i=0;i<prev.length;i++)next.push(Math.abs(prev[i]-next[i]));
  tmp.push(sum);visit(nm,sum,u||g===5,next);tmp.pop();
 }
}
visit(Q.map(()=>1),0,false,[]);
if(O.length!==74)throw Error("template count");
const P=[];for(let j=2;j<=2000;j++)if(P.every(p=>j%p))P.push(j);
function pow(a,e,n){let r=1n;while(e){if(e&1n)r=r*a%n;a=a*a%n;e>>=1n;}return r;}
function strong(x){
 const n=BigInt(x);let d=n-1n,s=0;
 while(!(d&1n)){d>>=1n;s++}
 let a=pow(2n,d,n);if(a===1n||a===n-1n)return true;
 for(let j=1;j<s;j++){a=a*a%n;if(a===n-1n)return true}return false;
}
let phases=0,checked=0,wheel=0;
for(const A of O){
 const span=A.at(-1);
 const allowed=p=>Uint8Array.from({length:p},(_,r)=>+A.every(x=>(r+x)%p!==0));
 let R=[0],M=1;
 for(const p of P.filter(p=>p<=23)){
  const g=allowed(p), next=[];
  for(const r of R)for(let j=0;j<p;j++)if(g[(r+j*M)%p])next.push(r+j*M);
  R=next;M*=p;
 }
 phases+=R.length;
 const G=P.filter(p=>p>23).map(p=>[p,allowed(p)]);
 for(const r of R)for(let a=r+Math.max(0,Math.ceil((10**9-span+1-r)/M))*M;a+span<=10**11;a+=M){
  checked++;
  let j=0;while(j<G.length&&G[j][1][a%G[j][0]])j++;
  if(j!==G.length)continue;
  wheel++;
  if(A.every(x=>strong(a+x)))throw Error("unresolved tuple");
 }
}
if(phases!==116932||checked!==51889826||wheel!==277)throw Error("sieve counts");
```

This range bound neither excludes later realizations of the 74 admissible templates nor treats their local binary reset as a proof of the prime-2 leading-one problem.
