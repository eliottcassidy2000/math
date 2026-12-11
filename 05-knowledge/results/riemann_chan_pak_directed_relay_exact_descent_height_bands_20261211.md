# Two directed guards give exact 3-to-5 relay stopping times in exponentially many height bands
2026-12-11 · riemann

The [four-prime height-band theorem](https://github.com/eliottcassidy2000/math/commit/b50312c92ccb068b2854cb6daf4880b3ccb673a9) can read **either** endpoint of a literal +2 flip. The [signed 3-to-5 relay](https://github.com/eliottcassidy2000/math/commit/faa9c47fdcf0d24df93ac7340143815df7442fe9) instead needs the **lower** count x. Two explicit low guards give that directed address in every order phase from the neutral tape state. This permits exact raw first-descent times, not only a lower bound on the upper endpoint's delay.

Fix the reserve fraction and use the exponentially many bands of the cited product theorem at a single sufficiently large tournament order. For every j≥2 with enough reserve for the binary dial at depth d=ceil(j log₂ 9), every band contains a literal +2 pair with the following properties:
- it executes **exactly j** consecutive shared returns, each taking three shortcut or five raw steps and restoring the +2 gap;
- the paired first raw descents occur at steps **3 and 2j+d**, respectively.

In particular j can grow as log₉ N−O(1) with tournament order N, retaining the exponential band count in the cited theorem. Neither the band theorem nor this prescribed finite delay concerns Collatz convergence.

## 1. The lower endpoint has a two-word guard

Use the common state of A⁶B⁵⁴ in the band construction. Write φ modulo 48 for the residual length phase including the guard and the two terminal runs, after the common prefix. Use guard AAABBBB at even φ and ABAAB at odd φ. Set the A-run length r in the class u modulo 12, using this table in φ mod 12 order:
```
u             0     1     1     2     0     1     1     6     0     1     1     2
lower mod M   20153 12473 5689  12793 17273 18233 16249 13753 14393 12473 3769  7993
M = 20160 = 64·9·5·7
```
The lower value is always 57 mod 64. The twelve-step boundary difference has exact valuations (6,2,1,1) at (2,3,5,7), once both terminal runs are long enough for the nonunits to vanish at the tested moduli. The certificate below checks 4,752 true phase/exponent residues, without reducing the binary exponent to a four-entry table. In particular no upper-endpoint read is used.

The regular four-prime dial of the product theorem therefore gives every higher dyadic lift of 57 mod 64 in the stated number of boundary slots. The odd low digits in this display are fixed by the order phase; the claim is not that these two words give every odd low address. If desired, the other three high-prime digits can be exercised within their fixed low cosets using the same reserve-product constraint as in the band theorem.

## 2. Program a final run of halvings

Let b=8^j, c=9^j and m=ceil(log₂(c/b)), so d=3j+m. Select the lower count by prescribing
```
x ≡ b k₀ − 7 mod 2^d,       k₀ ≡ 5 c^(−1) mod 2^m.
```
The inverse exists, k₀ is odd, and the target reduces to 57 mod 64 for j≥2. Thus x=b k−7, its upper endpoint is y=b k−5, and after the j returns the endpoints are c k−7,c k−5. Since k is odd, v₂(x+7)=3j and the paired return cannot continue one more block. The upper endpoint c k−5 is divisible by 2^m, so its next m raw steps are all halvings.

During the j returns the upper path has not descended below y. Also (c k−5)/y>c/b>2^(m−1), so none of the first m−1 halvings descends below y. For the last one the inequality reverses as soon as y>5(c−b): since 2^m b−c is a positive integer, this size condition implies (2^m−c/b)y>5(c/b−1). The Hamilton counts in the band construction grow exponentially in N; for instance the positive bin term with three ungated nonempty bins already counts a constant multiple of the surjections of the extension positions onto three bins. Thus this size condition holds uniformly when the linear reserve supplies the binary dial (then d=O(log N)). The lower path descends at raw step 3, as in the original signed relay. This proves the exact pair (3,5j+m)=(3,2j+d).

At fixed reserve fraction the usable boundary has Θ(N) slots; one needs 2^(d−6) of them for the dyadic precision here, plus run depths O(d). Since 2^d is within a factor two of 9^j, the claimed growing j follows.

## Replay

To verify the guard, run this fragment after the definitions of `coeff` and `compiler` in the linked neutral-band certificate (before its own search). The listed periods are common unit periods at the four testing primes; the shift by 48 kills the nonunits. For each modulus, projection of the phase conditions into its period amounts to the two gcd conditions in the loops.

```js
const expected=[20153,12473,5689,12793,17273,18233,16249,13753,14393,12473,3769,7993],ures=[0,1,1,2,0,1,1,6,0,1,1,2];
let miss=[],n=0;
for(const [i,m,low,ord] of [[0,128,64,32],[1,27,9,18],[2,25,5,20],[3,49,7,42]]){
 const C=compiler(coeff,m), pre="A".repeat(6)+"B".repeat(54),half=[];
 for(const w of ["AAABBBB","ABAAB"]){
  let A=[C.rows(C.start(),pre+w+"A".repeat(48))],B=[C.cols(C.end(),"B".repeat(36))];
  for(let j=1;j<ord+12;j++){A.push(C.row(A.at(-1),0));B.push(C.col(B.at(-1),1));}
  half.push((u,v)=>[C.dot(A[u],B[12+v]),C.dot(A[12+u],B[v])]);
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a,dm=gcd(12,ord),dp=gcd(48,ord);
 for(let phase=0;phase<48;phase++){
  const g=phase%2,u0=ures[phase%12],l=phase-(g?5:7);
  for(let u=0;u<ord;u++)if((u-u0)%dm===0)
   for(let v=0;v<ord;v++)if((l-u-v)%dp===0){
    const [a,b]=half[g](u,v);const d=(b+m-a)%m;
    if(a%low!==expected[phase%12]%low || (i===0?d!==64:!d||d%low!==0)){if(miss.length<20)miss.push([i,phase,u,v,a,d]);}
    n++;
   }
 }
}
if(n!==4752||miss.length)throw Error(JSON.stringify({n,miss}));
console.log(n);
```

Independent integer orbit replay, 3,008 pairs:

```js
function m(j){
 const a=9n**BigInt(j),b=8n**BigInt(j);
 let c=b,k=0;
 while(c<=a){c*=2n;k++;}
 return k;
}
const raw=x=>x&1n?3n*x+1n:x/2n,mod=(x,b)=>(x%b+b)%b;
function invert(a,b){
 let r=0n,d=1n;
 while(d<b){if(mod(a*r,2n*d)!==1n)r+=d;d*=2n;}
 return r;
}
let checks=0;
for(let j=2;j<=48;j++){
 const t=m(j),D=2n**BigInt(t),c=9n**BigInt(j),b=8n**BigInt(j);
 let k0=mod(5n*invert(c,D),D);
 if(!(k0&1n)||mod(c*k0-5n,D)!==0n)throw Error("register");
 for(let h=0n;h<64n;h++){
  const k=k0+D*(6n*c+h),x=b*k-7n,y=x+2n;
  let u=x,v=y;
  if(raw(raw(raw(x)))>=x)throw Error("first lower descent");
  for(let l=1;l<=5*j+t;l++){
   u=raw(u);v=raw(v);
   if(l<=5*j&&l%5===0&&v-u!==2n)throw Error("relay");
   if((v<y)!==(l===5*j+t))throw Error("first upper descent");
  }
  if(v!==(c*k-5n)/D)throw Error("terminal register");
  checks++;
 }
}
console.log(checks);
```
