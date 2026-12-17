# First double reflections of the ternary address

Earlier [robust cutoff tables](https://github.com/eliottcassidy2000/math/blob/cf611ff103ca49349d0c465aa75bb0117611e02a/research/collatz-pell-ternary-mark-robust-cutoff-table-to-depth13.md) had at most one lane-compatible reflecting row agree for any two different target addresses. This is eventually false, but the first counterexamples occur far above the small-error cutoff.

On the lane e≡1 mod 3 call a Pell-square row *strong* at depth a when its prime-level period is divisible by 3^a. The following are the **least maximum primes** at which two strong rows can agree on two exponents with distinct target addresses mod 3^a. The pair in each row is unique at the first cutoff among the strong rows.
```
depth a   first prime pair           # strong rows through cutoff
8         183707, 14184881              164
9         133805033, 360238267          1072
10        501444107, 761614003           737
```
In all three examples one can keep **every weaker prime row equal**, not just the selected weaker rows in the original verifier. Thus the reflection discount in the report-distance bound genuinely becomes at least two. This neither supplies a third Collatz join nor extends the 84-step result.

## Criteria and replay

If strong reports agree for distinct target addresses, they must both reflect: e+f=c_i mod L_i. In the initial lane this requires c_i≡2 mod 3. Two such rows are compatible precisely when the centers agree mod gcd(L₁,L₂). For the displayed witnesses both periods are odd; a common sum is therefore attainable with even parity. Choose the difference to be the lcm of twice the lower periods and 3^(a−1), which has 3-valuation exactly a−1. Solving for the two exponents gives the lane and target separation, makes the two strong rows reflect, and keeps all weaker rows periodic. Translation by the full clock makes both exponents positive.

For sharpness scan primes in increasing order satisfying p≡±1 mod 2·3^a; only these can have a strong period, by the quadratic norm-one group order. Compute the actual period d of V=49+20√6. Let A=7+2√6, B=7−2√6. Before finding a center, reject if A^d≠B^d (no center) or if A^(d/3) V^(2d/3)≠B^(d/3) (no center in the lane). These two exact checks greatly shorten the search. For a passing row solve A V^c=B by baby-step/giant-step and test all earlier lane-reflecting centers. Direct exponentiation checks each recorded center separately.

```js
function isP(n){if(!(n%2))return n===2;for(let d=3;d*d<=n;d+=2)if(!(n%d))return false;return n>1;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function probe(p,sign,low){
 const P=BigInt(p),m=x=>(x%P+P)%P, mul=([x,y],[a,b])=>[m(x*a+6n*y*b),m(x*b+y*a)];
 const pow=(x,n)=>{let y=[1n,0n];for(;n;n=Math.floor(n/2),x=mul(x,x))if(n%2)y=mul(y,x);return y;};
 const pp=(x,n)=>{let y=1n;for(;n;n/=2n,x=m(x*x))if(n%2n)y=m(y*x);return y;};
 if((pp(6n,(P-1n)/2n)===1n?1:-1)!==sign)return;
 const V=[49n,20n],A=[7n,2n],B=[7n,P-2n];
 let d=(p-sign)/2, z=d,qs=[];for(let i=2;i*i<=z;i++)if(z%i===0){qs.push(i);while(z%i===0)z/=i;}if(z>1)qs.push(z);
 for(const q of qs)while(d%q===0&&pow(V,d/q).every((x,i)=>x===BigInt(1-i)))d/=q;
 if(d%low)return;
 const tA=pow(A,d),tB=pow(B,d); if(tA[0]!==tB[0]||tA[1]!==tB[1])return {p,d,b:null,safe:true};
 const tC=mul(pow(A,d/3),pow(V,2*(d/3))),tD=pow(B,d/3); if(tC[0]!==tD[0]||tC[1]!==tD[1])return {p,d,b:null,safe:true};
 const s=Math.ceil(Math.sqrt(d)),tab=new Map();
 let x=A;for(let j=0;j<s;j++,x=mul(x,V))tab.set(x.join(),j);
 const W=pow(V,(d-s%d)%d);x=B;let b=null;
 for(let i=0;i<s;i++,x=mul(x,W)){const k=tab.get(x.join());if(k!==undefined){b=(i*s+k)%d;break;}}
 return {p,d,b,safe:b===null||b%3!==2};
}

for(let a=8;a<=10;a++){
  let active=[],rows=0,hit=null;
  const q=3**a;
  for(let k=1;k<=12000&&!hit;k++)for(const sig of [-1,1]){
    const p=2*q*k+sig;if(!isP(p))continue;
    const v=probe(p,sig,q);if(!v)continue;
    rows++;if(v.safe)continue;
    const ties=active.filter(x=>(x.b-v.b)%gcd(x.d,v.d)===0);
    if(ties.length){hit={a,rows,k,v,ties};break;}
    active.push(v);
  }
  if(!hit)throw [a,"raise search ceiling"];
  for(const row of [hit.v,...hit.ties]){
    const m=BigInt(row.p), mul=([a,b],[c,d])=>[(a*c+6n*b*d)%m,(a*d+b*c)%m];
    let x=[7n,2n],V=[49n,20n],n=row.b;
    for(;n;n=Math.floor(n/2),V=mul(V,V))if(n%2)x=mul(x,V);
    if(x[0]!==7n||x[1]!==m-2n)throw row;
  }
  console.log(hit);
}
```

In particular, the next-depth reflection clash from the small prime bank is a finite phenomenon, not a structural ban on compatible reflecting centers.
