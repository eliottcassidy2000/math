# The strength of a hidden Gilbreath spike is not monotone

This is a refinement of the [sharp two-spike depth 491](https://github.com/eliottcassidy2000/math/blob/89c18d63a5fa3617ca3f1d18a18a0169065385ca/research/nemenyi-gilbreath-cap-twelve-two-hidden-spikes-sharp-491.md), compared with [cap ten, depth 221](https://github.com/eliottcassidy2000/math/blob/cd99276cb2b9d869407232088f2a0b189f8e6f1a/research/hadamard-gilbreath-sharp-hidden-two-and-three-spike-depths.md). Here a growing gap has coefficient t or 1 in a common scale H; all ordinary entries are bounded as H grows. The apex's H-coefficient is obtained by applying the absolute-difference triangle to the coefficients alone, since |H u + O(1)| = H|u|+O(1). These claims concern the wheel-admissible splice model, not consecutive primes or the leading wall from 2.

## First activation band and two distinct strength budgets

At depth 491 use offsets 164 and 327 in the input row of length 492. For 0 <= t <= 1/198, the apex coefficient is:

| t interval | coefficient |
|---|---:|
| [0,1/201] | 0 |
| [1/201,1/200] | 402t−2 |
| [1/200,1/199] | 2t |
| [1/199,1/198] | 2−396t |

It is again zero on [1/198,2/391], after which the coefficient is 782t−4 up to 5/977. Thus a larger second gap may turn off an orange apex. At cap ten the depth-221 pair at offsets 74 and 147 has slope 2t throughout [0,1/91]: no positive lower strength is required there. In particular a proof test that only raises weak spike weights is not monotone under this model.

Among positive integer weights at cap twelve and depth 491, the minimum possible largest weight is 40, uniquely attained by (33,40) up to reversal. The minimum total is instead 59, uniquely attained by (13,46). Using the same aligned copies of W and same wheel-multiple constraint as in the depth-491 reference, (33,40) gives the full apex 2H−4470109027444406 for H>=7274225047997142. The H bound is sufficient, not asserted necessary. The formulas price mixed interactions after the bounded arms have been fixed; they do not assert that either response is attained by prime gaps.

## Exact verification

On the right of a rational boundary p/q, the sign of u t+v is the sign of up+vq, with the sign of u breaking a zero tie. Every signed output with negative slope stays nonnegative up to its first root. Take the minimum of those roots over the entire triangle; this proves the recurrence on the whole chamber, with continuity at its endpoints. Merge adjacent chambers with equal apex formulas. The integer census below uses the union of both finite budgets, with reflection removing duplicate weight orders.

```js
function chamber(n,j,k,p,q){
 let a=new Int32Array(n), b=new Int32Array(n);a[j]=1;b[k]=1;
 let rn=1,rd=1;
 for(let l=n-1;l>=1;l--) for(let i=0;i<l;i++){
  let u=a[i+1]-a[i],v=b[i+1]-b[i],s=u*p+v*q;
  if(s<0||s===0&&u<0){u=-u;v=-v;}
  if(Math.abs(u)>1e7||Math.abs(v)>1e7||!Number.isSafeInteger(s)) throw Error("use BigInt");
  if(u<0&&v*rd<rn*(-u)){rn=v;rd=-u;}
  a[i]=u;b[i]=v;
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;let g=gcd(rn,rd);
 return [rn/g,rd/g,a[0],b[0]];
}
let p=0,q=1,A=[];
while(p*977<5*q){
 let r=chamber(492,164,327,p,q);
 if(r[0]*q<=p*r[1])throw Error("not increasing");
 let z=A.at(-1);
 if(z&&r[2]===z[2]&&r[3]===z[3]) A[A.length-1]=r; else A.push(r);
 [p,q]=r;
}
if(String(A)!=="1,201,0,0,1,200,402,-2,1,199,2,0,1,198,-396,2,2,391,0,0,5,977,782,-4")throw Error("cap 12");
if(String(chamber(222,74,147,0,1))!=="1,91,2,0")throw Error("cap 10");
let positive=[];
for(let y=1;y<=58;y++)for(let x=1;x<=y&&(y<=40||x+y<=59);x++){
 let a=new Int32Array(492);a[164]=x;a[327]=y;
 for(let l=491;l>=1;l--)for(let i=0;i<l;i++)a[i]=Math.abs(a[i+1]-a[i]);
 if(a[0])positive.push([x,y,a[0]]);
}
if(String(positive)!=="33,40,2,13,46,2")throw Error("integer census");
```

For the complete affine replay use function go in the depth-491 reference with [33,40] in place of [13,46].
