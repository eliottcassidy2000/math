# Exact count of the worst Pascal rounding syndromes

The [sharp rounding-loss theorem](https://github.com/eliottcassidy2000/math/blob/dfc98d25cba3741ac33271c04f4ae4144c0943e3/research/euclid-gilbreath-pascal-rounding-sharp-worst-defect.md) reduces an equal-chain binary Gilbreath lift to the covering radius of a short residual cyclic code. Here is the exact frequency of the worst syndrome, not just its cost.

Use h>0 omitted checks, R the least power of two ≥h and d=R−h. If d=0 the sole farthest word is all ones. If d>0, let P be the least power of two ≥d and let q=R/(2P). There are exactly
```
binom(2q,q)^P / 2^d
```
different residual syndromes at the maximum loss. Among the 2^h syndromes the exact fraction is (binom(2q,q)/4^q)^P. This counts syndromes in the binary model, not prime prefixes. All are realizable in the zero-rounded-cost class of the source theorem, with the prescribed equal chain length.

## Character balance makes the converse exact

Write R=2s. The residual code of dimension d is of the form (c,c), where c satisfies the order-d adjacent-XOR recurrence on the circle of length s. Choose a target (a,b). Call i *equal* if a_i=b_i, and assign that equal pair the sign (−1)^(a_i); use sign weight zero for an unequal pair. If the target's distance to the code is maximal, then its distance to **every** codeword must be s: the code contains the all-ones vector, so distances to complementary codewords sum to 2s. Conversely that condition plainly suffices.

For a codeword (c,c), its distance differs from s by the negative of the signed sum over equal pairs, with each sign multiplied by (−1)^(c_i). The functions c↦(−1)^(c_i) are characters of the linear recurrence space. Distinct characters are independent by orthogonality. The coordinate characters coincide exactly for i in the same residue class modulo P. Indeed every such sequence has period dividing P by (1+S)^P=1+S^P. A sequence of exact period P is given by the Pascal column binom(i,d−1) mod 2: it has the required recurrence, and if P>1 its shift by P/2 differs by the nonzero lower Pascal column, since d−1≥P/2. For P=1 the statement is immediate. Existence of a sequence of exact period P rules out any extra coincidence of coordinate characters.

Therefore the exact worst-case criterion is signed balance on each of the P classes of pairs. Each class contains q pairs, each with two ordered unequal choices of sign weight zero, one positive equal choice, and one negative equal choice. The number of balanced choices is the constant coefficient of (2+z+z^(−1))^q, namely binom(2q,q). Multiply across the classes. Finally each syndrome contains exactly 2^d target words, all with the same nearest distance, so divide by 2^d.

For example R=16 and h=7 do not satisfy the normalization R least dyadic ≥h; using the normalized R=8 gives d=1, P=1, q=4, and 35 of 128 syndromes attain the worst loss. With R=16,h=9 the parameters are d=7,P=8,q=1 and 2 of 512 syndromes attain it. In the special case d=P, the recurrence space is all period-P sequences. Then the whole syndrome distance distribution has generating polynomial
```
2^(−P) [ sum_(i=0)^(2q) binom(2q,i) X^min(i,2q−i) ]^P.
```
Multiply distance exponents by the common chain length to obtain the actual loss. This stronger conclusion uses full independence only at d=P.

## Small exact replay
```js
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
function dif(x,d,R){for(let j=0;j<d;j++)x^=(x>>>1)|((x&1)<<(R-1));return x;}
function bin(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;}
for(let R of [2,4,8,16])for(let h=R/2+1;h<=R;h++){
 const d=R-h, code=Array.from({length:1<<R},(_,i)=>i).filter(w=>dif(w,d,R)===0);
 let worst=0,cnt=0;
 for(let w=0;w<(1<<R);w++){
  let cost=R;for(const v of code)cost=Math.min(cost,pc(w^v));
  if(cost>worst){worst=cost;cnt=0;}if(cost===worst)cnt++;
 }
 if(!d){if(worst!==R||cnt!==1)throw Error('zero code');}
 else{const P=2**Math.ceil(Math.log2(d)),q=R/(2*P);if(worst!==R/2||cnt!==bin(2*q,q)**P)throw Error('count');}
}
```
No assumption is made that actual consecutive-prime parity words sample the residual syndromes uniformly.
