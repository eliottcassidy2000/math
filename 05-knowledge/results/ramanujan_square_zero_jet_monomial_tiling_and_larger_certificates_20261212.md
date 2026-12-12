# Square-zero populations: monomial growth is a translate-packing problem

**Result.** For fixed short monomial tags, adding r order-two marks at the dimension-bound slope with bounded overhead is possible exactly when their lower short-address set tiles Z by translation. In particular, for any s≥1 marks of cutoff 4 and r marks of cutoff 2, together with one long dyadic cutoff D≥4, the optimal monomial target cutoff is
    D[(s+1)r + O_s(1)].
So the monomial penalty at fixed s is bounded independently of r in units of D. Separately, exact two-height nonlinear certificates extend [Cauchy's square-zero lift](https://github.com/eliottcassidy2000/math/commit/6c70ff13d1ec963dfafe08ea92f0b83206605a01) to all s≤15 for cutoff 4 and all s≤7 for cutoff 8.

## The exact tiling criterion for fixed tags

Take s short marks of equal cutoff P, a long cutoff D divisible by P, and r square-zero marks. Fix integer short tags a_i, meaning offsets relative to (D/P) times the exponent of the long monomial. Let S be their sums with multisets of length <P, and T their sums with length <P/2; assume S has no collisions. Write N=|S|, H=|T|, and let c_j be the offsets of the square-zero exponents relative to (D/2) times the long exponent. At top surviving weight D−1, filling out by the long exponent gives the tagged addresses
    S ∪ (c₁+T) ∪ ⋯ ∪ (c_r+T).
Two square-zero marks cannot occur in one visible word. All these sets must be disjoint. If the target cutoff is B, nilpotence forces each input exponent to be at least its cutoff ratio B divided by the input cutoff, so all the top words lie in the last floor(B/D) positions. They therefore pack N+rH distinct sites into this interval. This argument also holds for choices with slack or negative offsets.

If B/D≤rH+O(1) for unbounded r with the short tags fixed, the r translates of T alone leave only O(1) holes in their containing interval. There are arbitrarily long intervals with no holes. Translate the center of each such interval to zero and take a subsequence on which the finite local decisions of the translation set stabilize (diagonal compactness on binary coordinates). The limit tiles Z: each position is covered by exactly one translate, which is tested on a finite set of candidate offsets because T is finite.

Conversely a finite integer tile has a periodic tiling, by the standard periodicity result discussed in [Coven–Meyerowitz](https://arxiv.org/abs/math/9802122). Take r consecutive translates from such a tiling. Their union occupies a span rH+O_T(1). Shift the chosen translates beyond the fixed set S, keeping the gap bounded. If some a_i are negative, add a common constant C to the *long exponent* and choose the long slack to accommodate the fixed negative tags instead; the following explicit check avoids changing the tag set: take a fixed slack e≥0 divisible by D and P with e/P≥max_i(−a_i) and also −e<min S. Choose nonnegative translated offsets c_j as above, then v≥e+1+max of all listed sums. Send the long mark to u^v, short marks to u^((D/P)v+a_i), and square-zero marks to u^((D/2)v+c_j), at cutoff Dv−e. Nilpotence is satisfied and all address sums lie in an interval of width strictly less than v, so distinct weight windows are disjoint; every visible word survives. Thus B/D≤rH+O(1) for fixed P,D and tags. For nonnegative tags, e=0 works and the overhead is uniform in D.

## A universal cutoff-four application

Set H=s+1, and take a_i=i+3H·4^(i−1), i=1,…,s. The small contribution to a sum of at most three tags lies in [0,3s], strictly below 3H. Equality of sums forces equality of their low part and of every digit of the base-four high part. Thus S has all N=binom(s+3,s) distinct sums. Meanwhile T={0,a₁,…,a_s} is a complete system of residues modulo H. Hence T tiles by HZ. The explicit square-zero tags c_j=1+3a_s+jH for j=0,…,r−1 avoid S and give the stated uniform bound, without any search.

For s=2 one can instead take (a₁,a₂)=(1,5). Its ten sums of lengths ≤3 are 0,1,2,3,5,6,7,10,11,15. The translates of {0,1,5} beginning at 13+3j avoid this set and each other. In particular for r≥1 the target is at most D(16+3r), against a dimension lower bound D(10+3r). This does not claim the best additive constant, and the criterion for fixed tags need not characterize processes that change the short tags with r.

## Larger exact nonlinear ranges

The following reproducible two-height checks use [Cauchy's triangular block construction](https://github.com/eliottcassidy2000/math/commit/6c70ff13d1ec963dfafe08ea92f0b83206605a01) once the jets are verified. For P=4, s=8,…,15, fix the lower jet f_i≡u^i mod u^(s+1). For P=8, s=6,7, use a working cutoff-four jet as the lower jet. In each case the search changes only higher coefficients, and exact binary row reduction verifies both heights. It certifies, for every r and dyadic D≥P, the exact unrestricted cutoff D[binom(s+P−1,s)+r·binom(s+P/2−1,s)]. For example s=15 and P=4 costs D(816+16r); s=7 and P=8 costs D(3432+120r). The code checks 8,998 columns in the final certificates, separately from rejected candidates. No all-size existence theorem for optimal two-height jets is asserted.

The coefficient-block dictionary is analogous to the archive's [triangular tiling codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c): the top weight sees translated copies of one fixed local shape. An exact packing is an additive statement, distinct from the cyclic-unit Pascal obstruction of [Lagrange](https://github.com/eliottcassidy2000/math/commit/139156c13b8d091ef58dd1201be9059b740856c1). Here the output marks are literal monomials after dropping the common weight multiplier, not powers of a single principal unit.

```js
const bin=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return Math.round(a);};
let seed=0x123ab3ef;const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return BigInt(seed>>>0);};
function rand(N){let x=0n;for(let i=0;i<N;i+=32)x=(x<<32n)|rng();return x&((1n<<BigInt(N))-1n);}
function jet(f,p,N){
 const M=(1n<<BigInt(N))-1n,D=Array(N).fill(0n);
 const tables=f.map(y=>Array.from({length:16},(_,i)=>[0,1,2,3].reduce((z,j)=>i>>j&1?z^(y<<BigInt(j)):z,0n)));
 const mul=(x,i)=>{let X=0n;for(let j=0n;x;x>>=4n,j+=4n){const k=Number(x&15n);if(k)X^=tables[i][k]<<j;}return X&M;};
 const build=(start,h,z)=>{
  let x=z;
  while(x){const v=x.toString(2).length-1;if(D[v])x^=D[v];else {D[v]=x;break;}}
  if(!x)return false;
  if(h===1)return true;
  for(let i=start;i<f.length;i++)if(!build(i,h-1,mul(z,i)))return false;
  return true;
 };
 return build(0,p,1n);
}
function search(s,P,nested){
 const N=bin(s+P-1,s),H=bin(s+P/2-1,s),L=(1n<<BigInt(H))-1n;
 const low=nested??Array.from({length:s},(_,j)=>1n<<BigInt(j+1));
 for(let it=1;it<=80;it++){
  const f=low.map((x,i)=>i===0?2n:x|(rand(N)&~L));
  if(jet(f,P,N)){if(!jet(f.map(x=>x&L),P/2,H))throw Error("lower");return {s,P,N,H,it,f};}
 }
 throw Error("no certificate");
}
const results=[];for(let s=8;s<=15;s++)results.push(search(s,4));for(let s=6;s<=7;s++)results.push(search(s,8,search(s,4).f));
for(const {s,P,N,H,it} of results)console.log(s,P,N,H,it);
```
