# Exact Pascal support frontier at every width and every coefficient budget

Let F(n,k) be the minimum number of nonzero outputs on the first n binary subset addresses, over any field, for a coefficient polynomial with constant coefficient one and at most k nonzero terms. Write F(n,0)=∞. The [even-width two-sheet recursion](https://github.com/eliottcassidy2000/math/blob/e732a1a11ff324c2fba59d9c67ab8d67643cd397/research/gilbreath-pascal-exact-low-bit-recursion-dyadic-holes.md) has an exact odd-width counterpart:

```
F(2n+1,k) = min( F(n,k)+F(n+1,k),
                F(n+1,floor(k/2)),
                F(n,floor((k−1)/2)) )       (n≥1).
```

Together with F(1,k)=1 for k≥1 and F(2n,k)=min(2F(n,k),F(n,floor(k/2))), this determines the **entire** fixed-budget frontier, not just dyadic or last-tier budgets. One query uses O((1+log n)(1+log k)) memoized states: at any common depth the widths are the floor and ceiling of the starting width divided by the corresponding power of two. After a given number of budget halvings, the possible budgets are at most two adjacent integers (rounding either k/2 or (k−1)/2 each time). The witnesses also recurse.

## Lower bound on the two sheets

Split on the low coordinate, f=a+x_low b, with coefficient counts A,B. The longer even sheet is a on n+1 addresses, the shorter odd sheet is a+b on n addresses.

- With nonzero constant on a+b, both sheets have the pin, up to nonzero scaling. Their weight is at least F(n+1,k)+F(n,k).
- With zero constant on a+b and A≤floor(k/2), the longer sheet alone costs at least F(n+1,floor(k/2)).
- Otherwise the upper original coefficient slice b has nonzero constant and B≤floor((k−1)/2). Its output on n addresses is the difference between the two sheets, with the longer one restricted to the common addresses. Thus its support is at most the total observed weight, which is at least F(n,floor((k−1)/2)).

## The extra final coefficient closes the odd seam

Each of these three prices is attainable as a budget bound.

1. Use a polynomial independent of the low bit, chosen optimal on both n and n+1 at budget k. Such a common optimizer exists: restriction gives monotonicity, while zero-extending the coefficients can add at most one output. If the two optima agree, restrict an optimum on n+1; if they differ by one, zero-extend an optimum on n.
2. Multiply an optimum on n+1 at budget floor(k/2) by (1−x_low). Drop the last missing odd coefficient; it cannot contribute on the downset. The short sheet is zero and the longer sheet is the chosen polynomial.
3. Let a optimize on n within budget c=floor((k−1)/2). First take b=−a on the short sheet. In the even coefficient sheet add, if needed, one term at *address n* to kill the last even output. Its evaluations on earlier addresses vanish, since a bitwise supermask cannot be smaller. That extra coefficient has no odd partner. The cost is at most 2c+1, the only nonzero outputs are the original a-values on n addresses, and the constant remains one.

This third option is why simply substituting n+1 for both sheets misses a real asymmetric saving. The proof uses the same marked difference of sheets as the [apex uncertainty proof](https://github.com/eliottcassidy2000/math/blob/ed5c61ef6f0f9cd2d58b568cd9441710bc441f99/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md), but the retained last address is a constructive repair, not merely a lower bound.

## Small examples and replay

At widths 119, 123, 125, 126 and budgets 8 through 15, the exact output rows are respectively:
```
119: 15 15 15 15 14 14 12  8
123: 16 16 16 15 15 15 14 11
125: 16 16 16 16 16 15 15 13
126: 16 16 16 16 16 16 15 14
```
In particular a non-dyadic suffix deletion can skip intermediate support sizes, not just the even-width telescoping case. At budget five, widths 96–104 all need 24 outputs, and widths 105–112 need 25,26,27,27,27,28,28,28 respectively.

```js
const memo=new Map();
function F(n,k){
 if(k<1)return Infinity;
 if(k>=n)return 1;
 const z=n+':'+k;if(memo.has(z))return memo.get(z);
 const h=Math.floor(n/2),c=Math.floor(k/2);
 const v=n%2?Math.min(F(h,k)+F(h+1,k),F(h+1,c),F(h,Math.floor((k-1)/2))):
             Math.min(2*F(h,k),F(h,c));
 memo.set(z,v);return v;
}
for(let n=1;n<=18;n++){
 const vals=Array(n+1).fill(Infinity);
 for(let a=1;a<2**n;a+=2){
  let terms=0,outputs=0;
  for(let i=0;i<n;i++)terms+=(a>>i)&1;
  for(let r=0;r<n;r++){
   let b=0;for(let i=r;;i=(i-1)&r){b^=(a>>i)&1;if(!i)break;}
   outputs+=b;
  }
  for(let k=terms;k<=n;k++)vals[k]=Math.min(vals[k],outputs);
 }
 for(let k=1;k<=n;k++)if(F(n,k)!==vals[k])throw Error([n,k]);
}
```

All width/budget claims are for the marked subset-zeta support problem. They do not imply that a binary collar comes from an actual prime gap sequence, or bound integer magnitudes or the prime-2 wall.
