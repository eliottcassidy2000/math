# Composite bases have non-reflected shortest carry ties at five sites

The [prime-base shortest-word classification](https://github.com/eliottcassidy2000/math/blob/9dff42f57a713eb73a8dfaca4638520c24383ed1/research/euler-pascal-antidiagonal-all-shortest-words.md) finds only reflected templates and their reversals. Composite bases differ: for every fixed odd factor A≥3, infinitely many odd multiples q of A admit **zero-free shortest words of length five** with an antidiagonal ledger. The first example is base 9, ledger (6,−6), word (3,−3,2,−3,1). Length five is the earliest possible break of the reflected classification in any odd base.

For base 9 and this ledger there are exactly eight ordered shortest words: the six reflected templates or reversals, and that zero-free word and its reversal. This gives a minimum-size example of the [marked versus converse distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) within one named capacity band.

## Cancellation on a marked five-cycle

Use a word (a,−b,c,−d,e), with b,d>0 and a+c+e=b+d=s. Write T for its transfer trace and use the matching expansion of the five-cycle. The singleton term is zero (the total vanishes), leaving

    T/8 = 4abcde + q[cbd−c(ab+de)−ae(b+d)].

Set e=b and a=d−c. The bracket collapses to −ab(b+d+c), hence the remaining condition, when ab≠0, is

    q(b+d+c) = 4cbd.

This uses the named positions: the digit inventory by itself would not isolate this cancellation. In the strip c=2 it is the exact factor board

    (8b−q)(8d−q) = q(q+16).

For legal words in this strip the factors are both positive, since q=8bd/(b+d+2)<8 min(b,d). Conversely any positive ordered divisor pair of q(q+16) in the correct two residue classes mod8 gives b,d, and supplies a word when b,d,d−2,2 are nonzero legal digits and h<b+d≤2h. The last test certifies that five is shortest by the [sharp capacity theorem](https://github.com/eliottcassidy2000/math/blob/f76095be8d1a271591006812a719b2e3cd6f4512/research/pascal-odd-tie-sharp-length-antidiagonal-ledger.md). This is a separate factor board from the [period-nine nonzero-total affine rail](https://github.com/eliottcassidy2000/math/blob/79187ce5de4be4cbd6bd042e182bffebf2a9bfc2/research/pascal-period-nine-affine-rails-and-sum-lattices.md): here the total is zero and the individual ledger is fixed.

## Infinite family above each odd factor

Fix odd A≥3 and let B=(A−1)/2. Choose any odd k≥3 with k≡−12 mod (3A−4), and set

    q=Ak,    d=Bk,    b=A(Bk+2)/(3A−4).

Since 6B≡1 mod (3A−4), b is integral. The identity q(b+d+2)=8bd is immediate by substitution. Both b and d lie between 1 and h=(Ak−1)/2: for d this is immediate, and for b the bound reduces to Ak(2A−3)≥7A−4. Also d−2≥1 and 2≤h. Finally b>k/2 since A(A−1)>3A−4, giving s=b+d>k/2+Bk=q/2>h. All five letters are nonzero and legal, so the resulting shortest word and its reversal are not the reflected templates. The allowed k form an infinite odd progression. With A=3 the family starts at k=3, giving q=30t+9 and word (10t+1,−6t−3,2,−10t−3,6t+3).

For a three-site antidiagonal word the trace equals eight times the product of centered digits. Vanishing therefore forces a zero; the even position has prescribed nonzero sum, and a zero at either end forces the other two letters complementary. Thus one or three sites cannot break the reflected classification. The smallest odd composite base is 9 and does break it at five.

## Base-nine exact small replay

When s=6 in base 9, the two even positions are −b,−d with (b,d)=(2,4),(3,3),(4,2). Enumerate the first two odd letters and solve for the third by a+c+e=6:

```js
let out=[];
for(let b=2;b<=4;b++)for(let a=-4;a<=4;a++)for(let c=-4;c<=4;c++){
  let d=6-b,e=6-a-c;
  if(Math.abs(e)>4)continue;
  if(4*a*b*c*d*e+9*(c*b*d-c*(a*b+d*e)-a*e*(b+d))===0)
    out.push([a,-b,c,-d,e]);
}
if(out.length!==8 || out.filter(w=>w.every(Boolean)).length!==2)
  throw Error("census");
```

This settles the existence of composite exceptions already at the first possible length, but does not classify all composite shortest words or make a claim about consecutive primes.
