# The hard progression cuts the hidden multiplicity ceiling from fifteen to ten

Continuation of the [divisor packing](https://github.com/eliottcassidy2000/math/commit/db15e044c8f5cf2a47b4f078821a0d1533579ead), [formal exponent classification](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb) and [unconditional twenty-divisor witness](https://github.com/eliottcassidy2000/abstract-structures/commit/d443fd831ed74a2432f2c0af6f80c80bdeca9058) at 131→263. The formal multiplicity ceiling 15 ignores a constraint from the hard progression. **The true maximum total prime multiplicity of U is 10**, achieved at an actual prime with full row counts **(1,3)**. No Dickson hypothesis is used.

## A second clock on the exponents

Let p≡1 mod 840, p≡−1 mod 131 and 263, and (p+263)/4=786U with gcd(U,786)=1 and U>1. Require the companion row's full count to be 3. As in the linked proof, work in G=(Z/263)^×/{±1}, using logs to base 2 in Z/131. The forbidden support is S={0,±1,±2,±46,±47,±48,±49,±50}, and log(U)=46. If U=product q_i^e_i then only the zero word and the two fully synchronized words ±(e_i) may hit S in the centered exponent box. The packing gives product(e_i+1)=τ(U)≤22.

Now p=3144U−263 and p≡1 mod 840 force U≡26 mod 35. In particular U≡5 mod 7, which has order six. Consequently **gcd(6,e_1,…,e_s)=1**. This immediately kills the formal e=15 one-prime maximum (indeed all multiples of two or three in a single exponent). Testing only the signatures with product≤22, gcd=1 and sum≥10 leaves exactly e=(9,1), logs (67,98). In particular there is no hard-phase tuple of total multiplicity 11 or more. The search below covers all such shapes and assigns the last log from the total equation; no primality premise is used for the bound.

## Attainment with a prime input

    U = 43^9 · 95704327 = 48100287680587725819661
    p = 151227304467767809977013921
    (p+131)/4 = 3 · 12602275372313984164751171
    (p+263)/4 = 786U.

The certificate checks the primality of every listed prime, including p and the large remaining factor in the base row. Full complementary-divisor enumeration gives 1 and 3 unordered triples. This witness attains both τ(U)=20 and Ω(U)=10 simultaneously, with only two distinct primes. The four-distinct-prime maximum from the squarefree question is a different objective.

## Exact replay

```js
const S=new Set([0,1,2,46,47,48,49,50].flatMap(a=>[a,(131-a)%131]));
const mod=x=>(x%131+131)%131;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const out=[];
function test(E){
 const r=E.length;
 function read(G,i=0,z=0,zero=true,plus=true,minus=true){
  if(i===r)return zero||plus||minus||!S.has(mod(z));
  for(let b=-E[i];b<=E[i];b++)
   if(!read(G,i+1,z+b*G[i],zero&&b===0,plus&&b===E[i],minus&&b===-E[i]))return false;
  return true;
 }
 function choose(G,z){
  const i=G.length,L=i&&E[i]===E[i-1]?G[i-1]:1;
  for(let x=L;x<131;x++){
   if(i===r-1 && mod(z+E[i]*x)!==46)continue;
   const h=[...G,x];
   if(i<r-1)choose(h,z+E[i]*x);
   else if(read(h))out.push([E,h]);
  }
 }
 choose([],0);
}
function shapes(E=[],t=1,s=0,last=21){
 if(s>=10&&E.reduce((c,e)=>gcd(c,e),6)===1)test(E);
 for(let a=1;a<=last&&t*(a+1)<=22;a++)shapes([...E,a],t*(a+1),s+a,a);
}
shapes();
if(JSON.stringify(out)!=="[[[9,1],[67,98]]]")throw Error("multiplicity ceiling");

const cert={
 "151227304467767809977013921":[13n,[2n,2n,2n,2n,2n,3n,3n,5n,7n,157n,1117n,8027317n,10657281563n]],
 "10657281563":[2n,[2n,401n,797n,16673n]],
 "12602275372313984164751171":[6n,[2n,5n,19n,359n,532607n,6642637n,52222003n]],
 "52222003":[2n,[2n,3n,7n,79n,15739n]],
 "95704327":[5n,[2n,3n,3n,43n,53n,2333n]]
};
function pow(a,e,m){let z=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z;}
function prime(n){
 if(n<2n)return false;
 if(n<10000000n){for(let j=2n;j*j<=n;j++)if(n%j===0n)return false;return true;}
 const row=cert[n];if(!row)return false; const [a,F]=row;
 return F.reduce((x,y)=>x*y,1n)===n-1n && F.every(prime) &&
   pow(a,n-1n,n)===1n && F.every(q=>{
     const b=pow(a,(n-1n)/q,n)-1n;return gcd(n,b<0n?-b:b)===1n;
   });
}
const p=151227304467767809977013921n;
if(!prime(p)||p%840n!==1n||p%131n!==130n||p%263n!==262n)throw Error("input");
for(const [r,f,w] of [
 [131n,[[3n,1],[12602275372313984164751171n,1]],1],
 [263n,[[2n,1],[3n,1],[131n,1],[43n,9],[95704327n,1]],3]
]){
 const X=(p+r)/4n,N=p*X;
 if(f.reduce((s,[q,e])=>s*q**BigInt(e),1n)!==X||!f.every(([q])=>prime(q)))throw Error("factors");
 let D=[1n]; for(const [q,e] of [[p,1],...f])
   D=D.flatMap(s=>Array.from({length:2*e+1},(_,b)=>s*q**BigInt(b)));
 if(D.filter(F=>F<N&&(F+N)%r===0n).length!==w)throw Error("row count");
}
```

The conceptual move is an independent clock: the sign quotient controls which cofactor ratios can be seen, but the hard input phase controls the **whole exponent signature** through a different modulus. Solving the log packing alone cannot certify hard-phase attainability.
