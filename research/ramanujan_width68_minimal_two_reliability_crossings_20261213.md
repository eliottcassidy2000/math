# Width 68 is first for two crossings of symmetric five-block precision curves

**Exact integer and interval census.** Among pairs of symmetric integer five-block masks with common inner dimension and equal cut ranks, total width **68** is the least at which the equilateral reliability curves can reverse order twice. The first pair is unique (up to exchanging the masks and permuting blocks):
`
(3,4,16,16,29)   versus   (2,7,10,21,28).
`
Both retain 1378 cells. [The strict two-crossing witness](https://github.com/eliottcassidy2000/math/commit/9732e1bffb56b0f07618b0901fec75d2f34e8b17) was previously proved without minimality. The corresponding four-block census is [here](https://github.com/eliottcassidy2000/math/commit/928cfb383fe82f40b33397be8cc1f4672ecf09bd). We compare strict order reversals, not tangencies, and do not make a minimum-width claim over all numbers of blocks.

## 1. Eliminate all but 287 candidate pairs

At fixed width, group sorted positive integer 5-tuples by squared-width sum. That is exactly the equal-cut comparison at a shared inner width. The census compares 696,098 pairs through width 68. For Q_A(t)=∏(t+a_i), Q_A−Q_B has degree ≤2 since the first two elementary symmetric coefficients agree. The signed width-power sum on 1<s<2 is a nonzero factor times the Mellin transform of log(Q_A/Q_B). Its number of distinct zeros is bounded by the sign switches of that log ratio: if there were l+1 transform zeros and only l switches, a combination of those l+1 powers could be made to vanish at the l switches and have the same sign everywhere else. The exponential Chebyshev bound ensures no unintended zeros, so its pairing with the log ratio cannot vanish. This is proved in the linked witness. By the [two-way strict variation result](https://github.com/eliottcassidy2000/math/commit/8c3830521f97558090814ae3d8f48dd2b3668bc5), two primal reversals require two sign switches in the dual window, and thus two distinct positive roots of Q_A−Q_B. For a t²+b t+c this is the exact filter ac>0, ab<0, b²>4ac, leaving 287 pairs.

## 2. Exact sign certificates on the full window

Let t=2−s and v=3t/2, with 0≤v≤1. For a pair define the signed normalized power sum
`
G(t)=∑_(x signed) x² (exp(−t log x)−1)/t,
`
extended continuously at t=0. Normalizing by t removes the forced zero from matching the squared widths. Thus its signs on 0≤t≤2/3 are precisely the limiting entropy-window signs including both endpoints. It has at most two zero crossings by the above argument. If the endpoint signs are opposite, it cannot reverse order twice.

For the other pairs, certify a uniform sign by Bernstein coefficients, recursively subdividing [0,1] if needed. Here are explicit error bounds for the integer replay:

- Scale all real approximations by Q=10³⁰. Write x=2^k y, 1≤y<2, k≤6. To approximate each log y and log 2 use 50 terms of 2·atanh((y−1)/(y+1)), flooring each scaled term. The argument is at most 1/3. The tail is below 3^−100; including all floors and the factor k, the log error is below 1000/Q. Each approximation is nonnegative and at most log x<5. The derivative of (exp(−tℓ)−1)/t in ℓ has magnitude ≤1, including t=0 by continuity. Thus this incurs error ≤10·68²·1000/Q in G.
- Expand exp(−tℓ) to degree 36 and divide by t, obtaining a polynomial of degree 35 in v. Its pointwise remainder after summing ten signed terms is bounded by 10·68²·5³⁷(2/3)³⁶/37!, less than 10^−15. Coefficient truncations of the ten terms add at most 360/Q to the polynomial's error.
- The monomial to Bernstein transform uses b_j=∑_{i≤j} a_i binom(j,i)/binom(35,i). Integer truncation adds at most 36/Q to each coefficient. At a midpoint subdivision, repeated averages of neighboring coefficients accumulate at most 35/Q error per subdivision; convex averaging does not magnify inherited error. At depth ≤16, all errors together are smaller than 10^−12. The Bernstein basis is nonnegative and sums to one, so if all coefficients of a cell exceed the signed threshold 10^−12, the true G has that strict sign throughout the cell. This certification is not a floating-point sampling assumption.

The replay finds 53 opposite-endpoint pairs, 233 uniform-sign pairs, and one unclassified pair, the width-68 witness above. The witness is separately certified to have exactly two strict crossings, closing both minimality and uniqueness. Common norm and common inner width matter for the use of the Rényi comparison; nothing here asserts a wire-network upper construction.

The archived [Pollock pressure proof](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/pollock_renyi_twist_pressure_20261210.md) also distinguishes a strict entropy ordering from a removable Shannon zero, but uses a transfer matrix rather than Bernstein positivity. Here matching the squared widths removes exactly one trivial endpoint zero before interval certification.

## Replay (Node.js)

```js
let candidates=[],total=0;
for(let n=5;n<=68;n++){
  const bags=new Map(),w=[];
  function scan(lo,left,sum,S){
    if(left===1){
      w.push(sum);const key=S+sum*sum,e=[1,0,0,0,0,0];
      for(const x of w)for(let i=5;i>0;i--)e[i]+=x*e[i-1];
      const old=bags.get(key)??[];
      for(const [v,f] of old){
        total++;
        const a=e[3]-f[3],b=e[4]-f[4],c=e[5]-f[5];
        if(a*c>0&&a*b<0&&BigInt(b)**2n>4n*BigInt(a)*BigInt(c))
          candidates.push({n,w:[...w],v,a,b,c});
      }
      old.push([[...w],e]);bags.set(key,old);w.pop();return;
    }
    for(let x=lo;left*x<=sum;x++){w.push(x);scan(x,left-1,sum-x,S+x*x);w.pop();}
  }
  scan(1,5,n,0);
}
if(total!==696098||candidates.length!==287)throw Error("census count");
const C=candidates, Q=10n**30n, K=36,D=K-1,eps=Q/10n**12n;
const f=Array.from({length:K+1},()=>1n);for(let k=1;k<=K;k++)f[k]=f[k-1]*BigInt(k);
const bin=(n,k)=>f[n]/(f[k]*f[n-k]);
function lnNear(a,b){let z=0n;
  for(let j=0;j<50;j++){const k=BigInt(2*j+1);z+=2n*Q*a**k/(k*b**k);}
  return z;
}
const ln2=lnNear(1n,3n);
const coef=Array.from({length:69},(_,x)=>{
 if(!x)return [];
 let y=1,m=0;while(2*y<=x){y*=2;m++;}
 const L=BigInt(m)*ln2+lnNear(BigInt(x-y),BigInt(x+y));
 return Array.from({length:K},(_,j)=>{
  const k=j+1;
  return (k%2?-1n:1n)*BigInt(x*x)*L**BigInt(k)*2n**BigInt(j)/(Q**BigInt(j)*3n**BigInt(j)*f[k]);
 });
});
const strict=v=>v>eps?1:v< -eps?-1:0;
function suc(b,sg,depth){
 if(b.every(x=>strict(x)===sg))return true;
 if(!depth||b.every(x=>strict(x)===-sg))return false;
 let L=[b[0]],R=[b.at(-1)];
 while(b.length>1){b=b.slice(1).map((x,i)=>(x+b[i])/2n);L.push(b[0]);R.push(b.at(-1));}
 return suc(L,sg,depth-1)&&suc(R.reverse(),sg,depth-1);
}
let opposite=0, uniform=0, fails=[];
for(const a of C){
 const p=Array.from({length:K},(_,j)=>a.w.reduce((z,x)=>z+coef[x][j],0n)-a.v.reduce((z,x)=>z+coef[x][j],0n));
 const b=Array.from({length:K},(_,j)=>p.slice(0,j+1).reduce((z,x,k)=>z+x*bin(j,k)/bin(D,k),0n));
 const l=strict(b[0]),r=strict(b[D]);
 if(l*r===-1)opposite++;
 else if(l&&r&&suc(b,l,16))uniform++;
 else fails.push({a,l,r});
}
if(opposite!==53||uniform!==233||fails.length!==1||
   JSON.stringify(fails[0].a.w)!=="[3,4,16,16,29]"||
   JSON.stringify(fails[0].a.v)!=="[2,7,10,21,28]")
  throw Error("unexpected Bernstein census");
```
