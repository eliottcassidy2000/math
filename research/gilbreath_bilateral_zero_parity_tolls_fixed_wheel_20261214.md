# Both zero-parity rib tolls survive any fixed odd prime wheel

[Noether's actual-prime argument](https://github.com/eliottcassidy2000/math/blob/d3d2b1d88ff38bbef253f382623e880f30fefb56/research/gilbreath_zero_parity_tail_extra_prime_rib_toll_20261214.md) gives lower bounds 3m and 4m in the odd and even constant-parity families. Can the same interior wheel method force either bound higher, even if both ribs must stay cheap? No. A ramp, a reflecting midpoint, and a neutral two-gap loop produce arbitrarily long **odd** widths with both charges equal to the lower bound. This extends the [bilateral two-toll ramp](https://github.com/eliottcassidy2000/math/blob/cadbe7c89a2dcadb12f4a39ca6be99e4f1a83253/research/gilbreath_bilateral_toll_last_mark_20261214.md) into the constant-parity subfamilies, using the [figurate carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md).

## Construction and phase count

Let Q be a product of distinct odd primes not dividing m. Take positive integers b,a with gcd(a,Q)=1. Write each normalized inside gap as z_j=b+2a*y_j. Choose a nonnegative h satisfying b+a+2ah≡0 mod Q and use the index tape

    0,1,...,h, (h+1,h)^k, h−1,...,1,0.

Here the descending tail is empty at h=0, and choose k so the full tape has at least two entries. Both end gaps are b and every adjacent difference is 2a; therefore both full inward driver columns are (b,2a,0,...) and have charge m(b+2a). Every positive-depth parity read is zero. Taking a=1, b=1 or b=2 gives the respective actual-prime lower bounds as exact fixed-wheel model charges.

The rising partial-sum polynomial is S_j=aj²+(b−a)j=c+a(j+(b−a)/(2a))², c=−(b−a)²/(4a), interpreted modulo Q. The chosen h makes S_h=c+a and gap b+2ah=−a mod Q. Thus the peak ends at S_(h+1)=c. Each inserted pair is 0 mod Q, visiting only c and c+a. The full offset when the tape ends is C=2S_h+(b+2ah)=2c+a mod Q. On the descent every partial sum is C−S_j for an index on the rise. The modeled positions are P+2m times these partial sums with P≡2m s mod Q, and additionally P in any chosen reduced class mod 2m.

At any p|Q, set A=(−s−c)/a. All modeled positions are nonzero modulo p if A and 1−A are both nonsquares: the rise and the descent see the two reflected copies of the same quadratic image. If h≥Q the rise visits every quadratic value and the descent visits its full reflected image, so this criterion is also necessary. The number of such phases s modulo Q is exactly

    ∏_(p|Q) (p−χ_p(−1))/4.

Indeed the indicators for A and 1−A nonsquare have product (1−χ_p(A))(1−χ_p(1−A))/4. The apparent endpoints A=0,1 contribute zero. The two linear character sums vanish and Σ_A χ_p(A(1−A))=−χ_p(−1): by translating the variable one reduces to Σ_x χ_p(x²−1)=−1, which follows by counting (x−y)(x+y)=1 over F_p. All factors are positive. CRT joins the phases and the reduced class mod 2m independently. This count is for potential positions avoiding one fixed wheel, **not** for consecutive prime runs or a wheel growing with the width.

## Replay

```js
const primes=[3,5,7,11,13,17,19,23,29,31];
const rem=(x,m)=>((x%m)+m)%m;
let cases=0,tapes=0;
for(let W=3;W<=375;W+=2){
 const factors=primes.filter(p=>W%p===0);
 if(factors.reduce((x,p)=>x*p,1)!==W)continue;
 for(const b of [1,2]){
  const h=Array.from({length:W},(_,i)=>i).find(i=>rem(b+2*i+1,W)===0);
  const start=Array.from({length:W},(_,i)=>i).find(s=>factors.every(p=>{
   const sq=new Set(Array.from({length:p},(_,j)=>j*j%p));
   const inv4=Array.from({length:p},(_,j)=>j).find(j=>4*j%p===1);
   const c=rem(-((b-1)**2)*inv4,p);
   const A=rem(-s-c,p);return !sq.has(A)&&!sq.has(rem(1-A,p));
  }));
  if(start===undefined)throw Error(["start",W,b]);
  cases++;
  for(const k of [0,1,7,25]){
   const y=Array.from({length:h+1},(_,i)=>i);
   for(let j=0;j<k;j++)y.push(h+1,h);
   for(let j=h-1;j>=0;j--)y.push(j);
   const g=y.map(u=>b+2*u);
   let s=start;
   if(factors.some(p=>s%p===0))throw Error("initial");
   for(const x of g){s+=x;if(factors.some(p=>s%p===0))throw Error([W,b,k,s]);}
   if(g[0]!==b||g.at(-1)!==b||g.slice(1).some((x,j)=>Math.abs(x-g[j])!==2))throw Error("toll");
   tapes++;
  }
 }
}
console.log({cases,tapes});
```
