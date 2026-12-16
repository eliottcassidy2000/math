# The doubling collar has a binary ruler of gaps and a geometric height law

The [sharp fragmented collar](https://github.com/eliottcassidy2000/math/blob/4261e2e22f2d15bb2b200e878e39ab8cf3127e9a/research/gilbreath-safe-collar-sharp-exponential-components-and-odd-widths.md) has companions c_j=2^j−1 for j=0,…,w−1. Instead of listing its exponentially many bands, each band can be read directly from one binary integer. This complements [the general collar height histogram](https://github.com/eliottcassidy2000/math/blob/6b96c51f892c99548ede99aaabc95f25c0d630f7/research/littlewood-gilbreath-collar-linear-height-histogram.md).

For an output cap h with 0≤h≤w−2, there are exactly 2^(w−h−2) bands on nonnegative integer inputs. Each has length **2^(h+2)−3** (number of integers). Their centers in increasing order, indexed by i from zero, are
```
2^(h+1) + w − h − 3 + 2^(h+2) i − 2 popcount(i).
```
In particular, at cap one the centers are **w+8i−2 popcount(i)**. Between bands i and i+1 the number of unsafe integers is **1+2 v₂(i+1)**, independent of h. This is the binary ruler sequence in the interval gaps, not just an analogy from the appearance of the tape.

**Proof.** Since c_j−sum_(k<j)c_k=j, the inverse set remains initial through companion j=h and has upper endpoint 2^(h+1)−2 there. At j=h+1, both preimages lie in one interval centered at c_(h+1)=2^(h+1)−1, with radius 2^(h+1)−2. Its left endpoint is one. Every later fold reflects it (or its descendants) into two disjoint copies: the former maximum is h+sum_(k<j)c_k<c_j and the former set excludes zero. Thus the final centers have the last c as common offset and independent sign choices on c_(h+1),…,c_(w−2); if there are no remaining folds there is just the original center. The signed weights are superincreasing even after restricting to this suffix, so increasing the sign word in binary order increases the center. Relative to all negative signs, each 1 bit contributes twice its weight, which gives the formula. When adding one to a binary index, popcount changes by 1−v₂(i+1). Subtracting one band's length from the resulting center spacing gives the asserted unsafe gap. At h≥w−1 the safe set is simply [0,S+h], where S=sum c_j=2^w−w−1.

**Exact histogram on [0,S].** For h≤w−2, remove the final h inputs past S from the above bands. The number of safe inputs is 2^w−3·2^(w−h−2)−h. Taking differences yields:
- height 0: 2^(w−2) inputs;
- height k, 1≤k≤w−2: 3·2^(w−k−2)−1 inputs;
- height w−1: exactly one input.

For uniformly chosen incoming heights in that finite range, the limiting mass is 1/4 at 0 and 3/2^(k+2) at k≥1. This is a count of model inputs, not a probability distribution of the next prime gap. At the two width-five consecutive-prime grafts the cap-one centers are 5, 11, 19, 25, so the three failure gaps have lengths 1, 3, 1.

```js
const pop=i=>{let n=0;for(;i;i&=i-1)n++;return n;};
const v2=i=>{let n=0;while(i%2===0){n++;i/=2;}return n;};
for(let w=3;w<=15;w++){
 const C=Array.from({length:w},(_,j)=>2**j-1),S=C.reduce((a,b)=>a+b,0);
 const f=x=>C.reduceRight((v,c)=>Math.abs(v-c),x);
 const hist=Array(w).fill(0);
 for(let x=0;x<=S;x++)hist[f(x)]++;
 const expected=Array.from({length:w},(_,j)=>j===0?2**(w-2):j===w-1?1:3*2**(w-j-2)-1);
 if(hist.join()!==expected.join())throw ["histogram",w];
 for(let h=0;h<=w-2;h++){
  const size=2**(w-h-2),rad=2**(h+1)-2,got=[];
  for(let x=0;x<=S+h;x++)if(f(x)<=h){
   if(got.length&&got.at(-1)[1]+1===x)got.at(-1)[1]=x;else got.push([x,x]);
  }
  if(got.length!==size)throw ["count",w,h];
  for(let i=0;i<size;i++){
   const m=2**(h+1)+w-h-3+2**(h+2)*i-2*pop(i);
   if(got[i][0]!==m-rad||got[i][1]!==m+rad)throw ["band",w,h,i];
   if(i&&got[i][0]-got[i-1][1]-1!==1+2*v2(i))throw ["gap",w,h,i];
  }
 }
}
```
