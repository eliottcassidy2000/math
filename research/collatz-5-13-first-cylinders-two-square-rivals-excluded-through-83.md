# No two smaller square rivals through 83 on the first 5/13 join cylinders

On the two original length-71 cylinders at landings 5 and 13, **no seed with both integer square chords has two smaller fresh square rivals with both inverse lengths at most 83**. The proof is over all integral chord rays, not just the named corridor witness. It keeps the original branch and height floor, but does not require the deeper depth-64 no-111 continuation. The ordinary length-71 joins are unaffected.

The [previous all-word scan through 81](https://github.com/eliottcassidy2000/abstract-structures/blob/592aa90f9cde26f555faf0731429450fedd98a95/research/collatz-first-71-cylinders-double-square-sources-excluded-through-81.md) and [rival-norm proof through 82](https://github.com/eliottcassidy2000/math/blob/424a783c813330746a596fb6923236b9e93c6f12/research/collatz-first-71-cylinders-double-square-sources-excluded-through-82.md) distinguish the two local gates from an integer orbit. Here use the **chord** conic exactly once, rather than a different rival Pell equation for each word pair. The same screen excludes all cap-82 candidates.

## A three-prime chord-orbit screen

Write x=x₀+Sv with x₀=1019+512·3^14·12, S=8192·3^14, and take the [complete chord norm census](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md). The norm is X²−125995Y²=−2281206375, X=27875a, Y=80b. A single representative for each primitive root class suffices by that census. Roots with common divisor 15 cannot be marked because a² is a 3-unit. Eight primitive classes with common divisor five remain. The branch already fixes x mod 9 and removes another four. Retaining x mod 8192 and Y mod 16 groups the remaining four classes into two types with the following forced values of v. Type I consists of roots 12431135 and 78817120 in the census's positive-root convention; type II consists of 63850475 and 27397780.

| Prime | Type I v | Type II v |
| ---: | ---: | ---: |
| 13 | 5 | 5 |
| 17 | 11 | 4 |
| 19 | 13 | 11 |

These values do not depend on the deeper ternary join cylinder. Here is the exact local computation. At 2, the condition on x is a condition on X² mod 256, since x=(32(X/27875)²−85)/113. The modulus 256 also captures the Y mark. For p in the table, enumerate the actual point cycle at p with period L_p. If two exponents coincide modulo L_p, put g=gcd(L_p,3^12): the replay checks that the unit to the power g is ±1 modulo 9g. So the x residue mod 9g is attached to the same exponent class modulo L_p. For the dyadic conditions compare the exponent against allowable exponents mod the gcd of the dyadic period and L_p. These are necessary conditions and suffice to give the stated singleton seed projections; no claim of independent CRT choice among primes is required. No Y-divisibility test at 5 and no extra seed marking at 223 are needed in this relaxed screen.

## Apply the same seed to both inverse endpoints

Run the published exact word census at 83, retaining the dyadic square test, four-form modular tests, and the difference-of-squares bound. Counts of paired words at its three stages are (937,11,7) and (1431,9,7) on the two cylinders. For a surviving pair on v=r+Mt, both rival values are specified affine forms in t. At each prime in the table M is a unit, so each type's forced v gives a unique t. Evaluate the **two** endpoint forms on that t. Every one of the fourteen word pairs in each of the two possible types has a nonsquare endpoint at 13, 17 or 19. This excludes all remaining possibilities without a single separate rival norm equation. The [shared-seed register](https://github.com/eliottcassidy2000/math/blob/a5b5ebf6461d696fcdd10060a441c3e98286d7ba/research/collatz-branch12-depth64-dyadic-register-and-sharp-71-double-chord-joins.md) is free at 2 and 3, but these small odd constraints still survive on the same integral orbit.

## Replay

Use the `rows, analyze, unit, mul, pow, mod, gcd` definitions from the chord norm census (before its final verification), and `paired, bounded` from the all-word scan (before its final verification). Load the two sets in separate scopes or rename the duplicate helper `gcd`; their definitions agree on the positive integers used here. Then run this block. It returns the two prime vetoes for each candidate, one prime per type.

```js
const norm=analyze(rows[2]),D=norm.D,U0=unit(D);
const A0=27875n,S0=8192n*3n**14n,X0=1019n+512n*3n**14n*12n,Q0=256n;
function iv(x,m){let a=m,b=mod(x,m),u=0n,v=1n;for(;b;){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("nonunit");return mod(u,m);}
function nOf(X,p){return mod((32n*mod(X*iv(A0,p),p)**2n-85n)*iv(113n,p),p);}
function ring(R,p){let B=R.map(x=>mod(x,p)),q=B,L=[];do{L.push(q);q=mul(q,U0,D,p);}while(q.join()!==B.join());return L;}
let family=[[],[]];
for(const {d,states} of norm.tab)for(const {z,hits} of states){
 if(d%3n===0n||!hits.length)continue;
 const R=hits[0].slice(1).map(x=>x*d);
 if(pow(U0,1n,D,9n).join()!=="1,0"&&pow(U0,1n,D,9n).join()!=="8,0")throw Error("base 3");
 if(nOf(R[0],9n)!==mod(X0,9n))continue;
 let called=[12431135n,78817120n].includes(z)?0:[63850475n,27397780n].includes(z)?1:-1;
 if(called<0)throw Error("new family");
 const V=ring(R,Q0),need=mod((113n*X0+85n)/32n*A0*A0,Q0);
 const even=V.flatMap(([X,Y],i)=>Y%16n===0n&&X*X%Q0===need?[BigInt(i)]:[]);
 const expected=[[5n,11n,13n],[5n,4n,11n]][called];
 for(let [j,p] of [13n,17n,19n].entries()){
  const x=ring(R,p),L=BigInt(x.length),k=gcd(L,3n**12n),M=9n*k,e=pow(U0,k,D,M);
  if(e[1]!==0n||![1n,M-1n].includes(e[0]))throw Error("ternary period");
  const Vp=new Set();
  for(let i=0;i<x.length;i++){
    let bip=gcd(BigInt(V.length),L);
    if(!even.some(h=>mod(h-BigInt(i),bip)===0n))continue;
    if(nOf(mul(R,pow(U0,BigInt(i),D,M),D,M)[0],M)!==mod(X0,M))continue;
    Vp.add(mod((nOf(x[i][0],p)-X0)*iv(S0,p),p));
  }
  if(Vp.size!==1||!Vp.has(expected[j]))throw Error("seed phase");
 }
 family[called].push(String(z));
}
if(family.map(x=>x.sort().join()).join("/")!=="12431135,78817120/27397780,63850475")throw Error("orbit census");
const fences=[[13n,5n,5n],[17n,11n,4n],[19n,13n,11n]];
const certs=[];
for(const u of [693064755647n,7208444259323n]){
 const P=paired(83,u),R=P.out.filter(q=>!bounded(q));
 if([P.both,P.out.length,R.length].join()!==(u===693064755647n?"937,11,7":"1431,9,7"))throw Error("candidates");
 for(const q of R){
  const r=BigInt(q[0]),M=BigInt(q[1]),A=q[6].slice(0,2).map(x=>x.map(BigInt));
  let v=[];
  for(let b=0;b<2;b++){
    const fence=fences.find(([p,...marks])=>{
      const t=mod((marks[b]-r)*iv(M,p),p);
      return A.some(([z,c])=>{let x=mod(z+c*t,p);for(let y=0n;y<p;y++)if(y*y%p===x)return false;return true;});
    });
    if(!fence)throw Error("surviving word pair");
    v.push(String(fence[0]));
  }
  certs.push([q[0],q[2],q[3],v]);
 }
}
console.log(certs);
```
