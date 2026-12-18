# A joint dyadic–ternary survivor bound at the 144 and 1440 clocks

The [paired forward first-hit gate](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md) and the [joint inverse height fence](./collatz-0110-joint-reverse-cap-sharp-fourteen-prefix.md) constrain different addresses of the *same* marked minimum. Here they combine exactly by CRT. In the least-gap 0110 chart, suppose a hypothetical cycle has largest odd site strictly below (16m−1)/3. In the full parameter address space the surviving class fraction is below 2.87·10^−31 at the two 144 clocks, and below **6·10^−288** at the two 1440 clocks. This is a density bound, not an exclusion of every integer in that narrow height window.

## The backward gate

Write t=8s, m=25339+196608s. Trace the minimum backwards in the unknown odd cycle. Every predecessor exponent is in {1,2,3} under the stated cap, since an exponent at least four would require an odd site at least (16m−1)/3. If A_j is the sum of the first j exponents and y_0=m, then

    2^A_j = (y_j/m) · ∏_(i=1)^j (3+1/y_i).

The height requirement y_j≥m and the cap imply, uniformly with the +1,

    3^j ≤ 2^A_j < (16/3)(3+1/25339)^j.

Count all words in digits {1,2,3} that stay inside this running band. The count B_j overestimates valid backward words because it ignores target adjacency and ternary units. A fixed inverse word yields the necessary integrality condition 2^A_j m−c≡0 mod 3^j for an integer c determined by the word. Since m has coefficient 196608=3·2^16 in s, that condition determines at most one residue s mod 3^(j−1). Thus at most B_j such addresses remain.

## Exact CRT multiplication, with a single common minimum

The forward prefix certificate gives F_k binary words and hence at most F_k residues of s mod 2^k. Both gates use the same m(s); no independence of Collatz trajectories is assumed. Independence here is exactly CRT for moduli 2^k and 3^(j−1). The product F_k B_j bounds the number of unresolved classes of t modulo 2^(k+3)3^(j−1). The factor 2³ includes the previously excluded seven phases of t mod 8. At j=144 the backward endpoint sum can only be 229 or 230; at j=1440 it can only be 2283 or 2284. The complete prefix count is smaller than just testing those final values.

| forward k, backward j | unresolved class fraction |
|---|---:|
|144,144|<2.87·10^−31|
|1440,1440|<6·10^−288|

In particular this applies in the small nonempty local interval between the sharp affine height fence and the point at which exponent four becomes available. Cycles that reach higher can evade the three-digit backward grammar, so the estimate is not a global cycle argument.

## Exact replay

```js
function gate(k){
const DP=Array(k+1).fill(0n);let a=DP.slice();a[0]=1n;
const P=[1n],Q=[1n];for(let s=1;s<=k;s++){P[s]=76018n*P[s-1];Q[s]=25339n*Q[s-1];}
let b=0, den=196608n;const checkpoints={};
for(let j=1;j<=k;j++){
 den*=2n;while(531441n*P[b]<den*Q[b])b++;
 const next=DP.slice();for(let s=b;s<=j;s++)next[s]=a[s]+(a[s-1]??0n);
 a=next;
 if([12,32,144,1440].includes(j)){
 let x=1n,raw=0n;for(let s=0;s<=j;s++){if(s>=b)raw+=x;x=x*BigInt(j-s)/BigInt(s+1)}
 const y=a.reduce((u,v)=>u+v,0n);checkpoints[j]={b,n:y.toString(),terminal:raw.toString(),d:(2n**BigInt(j+3)).toString(),
 log2: Math.log2(Number(y.toString().slice(0,16)))+(y.toString().length-16)*Math.log2(10)-j-3};
 }
}return checkpoints;}
function revGate(K){
 const m=25339n, p=3n*m+1n;let Q=1n,P=1n, lo=0,hi=0,lo2=1n,hi2=1n;const a=[1n];let D=new Map([[0,1n]]), reports={};
 for(let j=1;j<=K;j++){
   Q*=m;P*=p;a[j]=3n*a[j-1];
   while(lo2<a[j]){lo++;lo2*=2n;}
   while(3n*hi2*2n*Q<16n*P){hi++;hi2*=2n;}
   const E=new Map();for(let x=lo;x<=hi;x++)E.set(x,(D.get(x-1)??0n)+(D.get(x-2)??0n)+(D.get(x-3)??0n));D=E;
   if([13,144,1440].includes(j))reports[j]={lo,hi,n:[...D.values()].reduce((a,b)=>a+b,0n).toString(),den:a[j-1].toString()};
 }return reports;
}
const f=gate(1440), r=revGate(1440);
if(r[144].lo!==229||r[144].hi!==230||r[1440].lo!==2283||r[1440].hi!==2284)throw Error("endpoints");
for(const [k,num,exp] of [[144,287n,33n],[1440,6n,288n]]){
 const n=BigInt(f[k].n)*BigInt(r[k].n),d=BigInt(f[k].d)*BigInt(r[k].den);
 if(n*10n**exp>=num*d)throw Error("joint bound "+k);
}
```

The two counts can be multiplied because the same integer coordinate is carried through both. Replacing that coordinate with a separate witness at each comparison would not give this constraint.
