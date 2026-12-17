# All-odd Collatz ascents: a double odd-step budget and a shifted-square veto

Use the positive shortcut T(n)=n/2 for even n and (3n+1)/2 for odd n. Suppose n>1 has k initial odd shortcuts, so k=v₂(n+1), and let y_j=T^j(n) for 1≤j≤k. All these landings are before any drop. A **fresh** rival at y_j comes in on the even edge, since the marked ascent comes in on the odd edge, and starts at a positive z<n. A reverse E is x↦2x and O is x↦(2x−1)/3, used only when integral.

**Odd budget.** If v₃(n+1)=0, every fresh smaller rival at y_j must use
```
h > 2j − (1+log(j+1))/(2 log(3/2))
```
odd inverse moves, with no limit on how many even inverses are allowed. In general, it must use at least j+v₃(n)+1 and at least j+4 odd inverses. At j=1 the latter bound is attained with five odd inverses on unbounded all-odd ascents. At j≥2, the exact h=j+4 case is impossible.

**Shifted-square answer.** If n+1 is a square, no y_j anywhere on the initial all-odd ascent makes **n+y_j** an ordinary square. There is still a literal shifted-square rail: y_j+1 is a square exactly for even j. These are two different tests, as in [Littlewood's pre-drop adjacent merges](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md). This does not apply to landings after the first even move, and does not assert a Collatz proof.

## 1. The zero shadow protects all the supplied ternary digits

Put s=j+v₃(n). We have y_j=(3/2)^j(n+1)−1. Attach the formal reference obtained by replacing n with zero, y0=(3/2)^j−1. The initial difference has ternary valuation s. Under E it is multiplied by two; O spends one ternary digit. Thus along a legal reverse word using at most s odd inverses the reference stays a dyadic rational, with its denominator dividing 2^max(j−ℓ,0) after ℓ inverses. To justify each division by three, before an O the real and reference arguments agree modulo 3 in the dyadic rationals since at least one unspent digit remains.

For the first j inverses, all-O gives the smallest possible reference (3/2)^(j−ℓ)−1, and the fresh E makes the actual reference strictly larger. This follows from monotonicity of both inverse maps and E(x)>O(x) for x≥0. At ℓ≥j the reference is therefore a positive integer and stays positive under any remaining legal inverse. If the slope of the inverse word is λ, the affine inverse has nonpositive intercept, so its value at y0 is at most λ y0 < λ(3/2)^j. Positivity and integrality give λ(3/2)^j>1. For ℓ<j the slope inequality already follows from h≤ℓ, namely λ(3/2)^j≥(3/2)^(j−ℓ). In both cases the real rival is strictly above n. Thus a smaller rival must spend more than s odd moves.

## 2. The negative shadow prices how fast the rival spends those digits

Attach a separate integer negative reference at −1. The difference from y_j has valuation
`s_minus=j+v₃(n+1)`.
The two budgets refer to different same-address shadows and cannot be interchanged.

For up to s_minus odd inverses, the negative reference stays integral. In its shifted coordinate u=−1−ref, fresh E takes 0 to 1. Later E sends u↦2u+1 and O sends u↦2u/3. The positive reference values on this inverse path are all distinct: their deterministic forward map reaches 0, which is fixed. If a prefix has b even inverses and o odd inverses, then
```
u = 2^(b−1)(2/3)^o · product(1+1/(2u_i))
  ≤ 2^(b−1)(2/3)^o P(b),
P(b)=product_(i=1)^(b−1)(1+1/(2i)).
```
Here the u_i before the later E steps are distinct positive integers. Since u≥1, the prefix that first uses s_minus odd inverses must have at least B even inverses, where B is the least b with 2^(b−1)P(b)≥(3/2)^s_minus. If a full rival uses fewer than s_minus odd inverses, use its actual h in place of s_minus in this argument. Equivalently, let o=min(h,s_minus), and define B from o. At the prefix first taking B even inverses, the negative shadow is still valid. The real value plus one, continued back to the rival source, is at least
```
2^B (2/3)^h [ (3/2)^j(n+1) − P(B)/2 ].
```
The bound follows by transporting the initial separation and subtracting the estimate on u; each subsequent O multiplies the shifted positive value by 2/3 and each E increases it. Since B≤o+1 and P(B)≤B, and (3/2)^j(n+1)≥s_minus+1, a smaller rival requires (3/2)^(h−j)>2^(B−1). Therefore
```
h > j + min(h,s_minus) − (1+log(min(h,s_minus)+1))/(2 log(3/2)).
```
In the branch h≥s_minus this is the claimed linear-in-j lower bound. For h<s_minus it instead rules out the branch whenever j≥(1+log(s_minus+1))/(2 log(3/2)). In particular when v₃(n+1)=0, the zero-shadow bound already gives h>j=s_minus; *then the near-double bound holds for every smaller rival*. Neither complex shadow is needed for the small universal bound below.

## 3. First-landing sharpness and the next landing

Every fresh word which uses an O starts with EE: y_j≡2 mod 3, so after the first E the residue is 1. Swapping an extra E to the right across O never increases the value, since O(E(x))=(4x−1)/3 and E(O(x))=(4x−2)/3. Thus the smallest affine lower bound is obtained by taking all h odd inverses immediately after EE, then the other E steps. For n≥3 and h≤j+3 even that lower value without the trailing doublings is at least n:
```
z+1 ≥ (2/3)^h (4y_j+1)
    ≥ (32/27)(n+1) − 3(2/3)^(j+3).
```
The relaxed intermediate value is positive here, so the trailing E cannot help. At h=j+4 the same calculation shows one trailing E is already too expensive, so the only candidate word is EE followed by j+4 O's. At j≥2 its starting 4y_j+1 has valuation exactly one at 3, as 4y_j+1=4(3/2)^j(n+1)−3. Hence it cannot supply that many divisions. At j=1, the word EEOOOOO works on n≡40 mod 81 and maps n to (64n−49)/81<n. Overlay n≡−1 mod 2^k by CRT for unbounded k. For example n=283 offers y_1=425 and rival 223. Following the rival forward first reaches 425 through the even edge.

## 4. The square veto is just mod 5 and mod 8

Modulo 5, (3/2)^j=(-1)^j. Thus at every odd j, n+y_j≡−2≡3 mod 5, impossible for a square on **any** initial all-odd ascent. For the even j of a shifted-square seed n+1=2^k m, k is even and m an odd square. The sum is (2^j+3^j)2^(k−j)m−2. If k−j≥2 it is 2 or 6 mod 8. If j=k≥4 it is 7 mod 8; at j=k=2 it is 3 mod 8. All fail. The statement about y_j+1 follows directly from its dyadic valuation k−j and its formula.

```js
const E=x=>2n*x, O=x=>{if((2n*x-1n)%3n)throw Error('illegal');return (2n*x-1n)/3n;};
for(let n=121n;n<=10000n;n+=162n){
 const y=(3n*n+1n)/2n;let x=E(E(y));
 for(let i=0;i<5;i++)x=O(x);
 if(x!==(64n*n-49n)/81n||x>=n)throw Error('sharp landing one');
}
for(let t=2n;t<=1000n;t+=2n){
 let n=t*t-1n, m=n+1n,y=n;for(let j=1;m%2n===0n;j++,m/=2n){
  y=(3n*y+1n)/2n;
  if([0n,1n,4n].includes((n+y)%8n)&&[0n,1n,4n].includes((n+y)%5n))throw Error('square veto');
 }
}
```

For the case v₃(n+1)=0, exact lower bounds from the B product and strict power comparison give at least 19 odd moves at j=10, 58 at j=30, and 251 at j=127. This is complementary to the [negative-110 spill bound](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-first-spill-negative-shadow-unbounded-length-exclusion.md): it is on the whole consecutive-odd ascent but not on the cooler landings after it.
