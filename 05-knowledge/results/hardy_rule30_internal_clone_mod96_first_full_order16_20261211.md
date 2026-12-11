# The first full binary–ternary base board of Rule 30 clone marks

**Exact finite threshold.** Allow the transitive cloning of any one marked vertex on the actual one-vertex-per-row Rule 30 tournament. The maximum seed order needed to realize **every odd residue mod 96** is exactly **16**. The scope is this marked Rule 30 family, with arbitrarily late positive clone widths. At the next ternary digit the apparent universality disappears: even all seed orders through 18 still miss (13 mod32, 0 mod9) and (13 mod32, 6 mod9), and no other odd dyadic × triadic cells modulo (32,9).

This follows the [six-mark compatibility obstruction](hardy_rule30_internal_clone_six_bank_joint_dyadic_triadic_atlas_20261211.md) and independently agrees with [Heraclitus's first repairs of the 23 mod32 lane](heraclitus_rule30_all_internal_marks_joint_235_sixteen_atlas_20261211.md): order 13 first reaches 0 mod3 there, and order 14 first reaches 1 mod3. The last missing mod96 cell is **(15 mod32, 1 mod3)**, not the one that originally exposed the phase obstruction.

## Exact base-board counts

Cumulative counts include source marks, which add a forced initial chain and produce constant counts. All counts concern feasible residues at arbitrarily late widths, not the set of actual integer values. The maxima in the table are seed order bounds, not clone width bounds.

| Max seed order | mod (32,3): /48 | mod (32,9): /144 | mod (32,27): /432 | mod (32,81): /1296 |
|---:|---:|---:|---:|---:|
| 11 | 32 | 92 | 266 | 792 |
| 12 | 36 | 106 | 314 | 938 |
| 13 | 44 | 126 | 378 | 1134 |
| 14 | 47 | 135 | 403 | 1208 |
| 15 | 47 | 139 | 415 | 1244 |
| 16 | 48 | 142 | 424 | 1271 |
| 17 | 48 | 142 | 424 | 1271 |
| 18 | 48 | 142 | 424 | 1271 |

[Weil independently found the order-16 threshold](../../research/rule30-internal-mark-first-full-two-prime-board-erasure.md) and also classifies minimum and erasure-resistant banks when 23 mod32 is fixed. The finer mod-9 holes and the all-depth last-lane repair above are separate checks.

At order 16, non-source marks 4, 6, and 14 each repair the last mod96 cell. In particular **mark 4 and width phase m≡1 mod4** fill the full refined rectangle
```
            (15 + 32 Z₂) × (1 + 9 Z₃).
```
This is an exact all-finer-precision lane, even though the entire base board has not been shown to lift. For the first repair of the original cell, order 13 mark 3 and m≡3 mod4 likewise fill (23+32Z₂) × (6+9Z₃).

## Two local slope certificates

For mark 4 at order 16, the coefficients of j^m, j=1,…,7, reduced modulo 2592=32·81, are
```
                2029, 642, 2454, 2508, 1104, 2016, 720 .
```
They suffice to determine the following leading valuations. At 2 the even bases die. In x=(m−1)/4 the unique lowest slope is j=3: v₂(A₃)=1, v₂(3⁴−1)=4. The j=5 and j=7 slopes have greater valuation. The geometric quotient divided by x−y has the claimed valuation from 2-adic lifting, so the scaled phase map is an isometry with image 15 mod32.

At 3 discard bases 3 and 6. Each nonconstant remaining coefficient is divisible by 3. Normalize the first slope by 9. Since log(j⁴)/3≡(j⁴−1)/3 mod3, the normalized derivative has residue 1 (sum the contributions at j=2,4,5,7). Higher x powers are divisible by 27 because k+1−v₃(k!)≥3 for k≥2. This gives an isometry after normalization by 9, and the initial stabilized residue is 1 mod9. CRT combines the 2- and 3-primary congruences in x, making m arbitrarily late.

For order 13 mark 3 the corresponding coefficients mod 2592 are 897,1185,810,552,168. At m≡3 mod4 the unique lowest dyadic slope again has valuation 5 at j=3. For the 3-adic read, the units j=2,4,5 have coefficient multiples of 3, the normalized first slope is 1 mod3, and the initial value is 6 mod9. This proves the first full repair rectangle.

## Exact finite replay

For each mark, delete it and the forced source, count old paths with ordinary or occupied ear gaps using subset DP over a degree tag, then transform the gap counts by k!S(m,k)=Σ_j(−1)^(k−j)binom(k,j)j^m, as in [Ramanujan's marked ear calculation](ramanujan_rule30_all_odd_collatz_cylinders_internal_clone_bank_20261211.md). All DP entries are reduced modulo 2592. It is a multiple of every modulus in the table, so no precision or large-integer assumptions enter. At widths m≥max(5,E), nonunit bases vanish from their respective local reads. Unit exponent periods then divide 8·3^(E−1), permitting a full exact cycle for each family. The replay checks 171 marked families and verifies both surviving next-digit holes.

```js
const MOD=2592;
const fac=(a,b)=>b<0||b>a?0:b===0?1:fac(a-1,b-1)+fac(a-1,b);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function form(M,cut){
 const old=Array.from({length:M.length},(_,i)=>i).filter(i=>i!==0&&i!==cut),n=old.length;
 if(!n)return [0,1];
 const bits=old.map(i=>old.reduce((m,j,k)=>m|(((M[i]>>j)&1)<<k),0));
 let O=0;for(let i=0;i<n;i++)O|=((M[cut]>>old[i])&1)<<i;
 const B=(1<<n)-1,I=B^O,K=1+Math.min(pop(O),pop(I)),L=K+1;
 const Z=new Uint32Array((1<<n)*n*L);
 for(let i=0;i<n;i++){const p=((1<<i)*n+i)*L;Z[p]=1;if(O>>i&1)Z[p+1]=1;}
 for(let s=1;s<B;s++)for(let u=s;u;u&=u-1){
  const i=31-Math.clz32(u&-u),p=(s*n+i)*L;
  for(let v=B^s;v;v&=v-1){
   const j=31-Math.clz32(v&-v),t=(((s|1<<j)*n+j)*L),norm=bits[i]>>j&1,ear=(I>>i&1)&&(O>>j&1);
   if(norm)for(let k=0;k<L;k++)Z[t+k]=(Z[t+k]+Z[p+k])%MOD;
   if(ear)for(let k=1;k<L;k++)Z[t+k]=(Z[t+k]+Z[p+k-1])%MOD;
  }
 }
 const cc=new Float64Array(L),A=new Float64Array(L);
 for(let i=0;i<n;i++)for(let k=0;k<L;k++){cc[k]+=Z[(B*n+i)*L+k];if(k&&(I>>i&1))cc[k]+=Z[(B*n+i)*L+k-1];}
 for(let k=1;k<L;k++)for(let j=1;j<=k;j++)A[j]+=cc[k]*((k-j)%2?-1:1)*fac(k,j);
 return [...A].map(a=>(a%MOD+MOD)%MOD);
}

const rem=(x,m)=>(x%m+m)%m, forms=[];
let M=[0],X=1;
for(let N=1;N<=18;N++){
 if(N>1){
  const v=N-1;for(let i=0;i<v;i++)M[i]|=(X>>i&1)<<v;
  M.push(((1<<v)-1)&~X);X^=(X<<1)|(X<<2);
 }
 let c=1;
 for(let v=1;v<N;v++){const A=form(M,v);forms.push([N,v,A]);if(v===1)c=rem(A.reduce((s,b,j)=>s+b*j,0),MOD);}
 forms.push([N,0,[0,c]]);
}
const desired=[[32,36,44,47,47,48,48,48],[92,106,126,135,139,142,142,142],
 [266,314,378,403,415,424,424,424],[792,938,1134,1208,1244,1271,1271,1271]];
const first=new Map();
for(let E=1;E<=4;E++){
 const q=3**E, seen=new Set();
 for(let N=1;N<=18;N++){
  for(const [n,v,A] of forms)if(n===N){
   const X=A.map((_,j)=>j%2?1:0),Y=A.map((_,j)=>j%3?1:0);
   for(let m=0;m<8*3**(E-1);m++){
    let a=0,b=0;for(let j=1;j<A.length;j++){a+=A[j]*X[j];b+=A[j]*Y[j];X[j]=X[j]*j%32;Y[j]=Y[j]*j%q;}
    a=rem(a,32);b=rem(b,q);
    if(!(a&1))throw Error('nonodd output');
    if(E===1&&!first.has(a*q+b))first.set(a*q+b,[N,v,m%8]);
    seen.add(a*q+b);
   }
  }
  if(N>=11&&seen.size!==desired[E-1][N-11])throw Error('census mismatch');
 }
 if(E===2&&[...Array(144)].some((_,i)=>{const a=2*Math.floor(i/9)+1,b=i%9;
   return !seen.has(9*a+b)!==(a===13&&(b===0||b===6));}))throw Error('hole mismatch');
}
console.log({marks:forms.length, first:[first.get(3*23),first.get(3*23+1),first.get(3*15+1)]});
```

**Further finite check.** Neither surviving mod-32×9 hole is hit by any of the 39 new marks at seed orders 19 and 20, including source marks. The same modular DP with branch cap extended to 20 and the final check limited to E=2 verifies this (each mark has the same 24 stabilized exponent classes). Thus the exact 142/144 board still holds through order 20. Higher E was not checked at those two orders.
