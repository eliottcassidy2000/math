# Period nine escapes the period-seven prime obstruction

For an odd prime base q, center each digit in [−h,h], h=(q−1)/2, and use the carry-parity matrix K(2x)=[[2x,q],[1,0]]. A tie is trace zero and we ask for a *nonzero* centered digit sum. [Euler's period-seven theorem](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) says that width seven works iff 4q−1 is composite.

**New result.** If 4q−1 is prime, all period-nine ties of nonzero sum have an exact factor and congruence description below. The first such base is **53**, where 4q−1=211. There are exactly **126,360** ordered nonzero-sum ties in this base. One centered witness is

    (26,0,26,0,1,−20,−2,6,−13),    sum 24.

Together with [Gauss's length-five/seven result](https://github.com/eliottcassidy2000/math/blob/e5304e2ef84aa3b789a39284b486737e71f6e50f/research/gauss-pascal-odd-period-parity-ties-five-and-seven.md), period nine is its first possible odd period. The old composite case also always gives period nine, by splitting any nonzero digit of a period-seven witness with an inserted zero between the pieces.

## Keep the order of both zero contractions

Reducing the trace mod q forces a zero. Contract it by K(2u)K(0)K(2v)=qK(2(u+v)), cyclically, and repeat: after the first contraction all entries are at most q−1 in magnitude, so the second zero is genuine. Trace zero and centered sum are preserved. The remaining word has length five.

If it has a zero, contract it to a triple (a,b,c) with equation 4abc+q(a+b+c)=0. Nonzero sum forces every entry nonzero, hence at least one entry is a nonzero multiple of q. After three contractions each entry is a sum of at most four original digits; there can be at most one summing at least three other than singletons in the following precise sense: two *disjoint* groups of three would require at least four merges. Therefore only one entry can be a nonzero multiple of q and it is ±q, since 4h<2q. By reversal of all centered signs assume a=q. The other two have magnitudes ≤q−1. The period-seven factor equation (4b+1)(4c+1)=1−4q would now force one of them to equal −q (the only allowed signs and congruences for the trivial absolute factor pair), impossible. Thus if 4q−1 is prime, the length-five word has no zero.

Its trace modulo q forces a nonzero multiple of q. After two contractions this can only be a merged group of three original nonzero digits q or −q. Both contractions must have been used on that group, so the original word has precisely the two zeros in a unique cyclic segment (u,0,v,0,w). Normalize the sign to u+v+w=q. After contraction, the remaining ordered word is (q,b,c,d,e) with b,c,d,e original nonzero centered digits.

## A divisor test with two named ends

The five-letter trace expansion gives

    4cd(4be+b+e) + 4q(bc+de+be) + q(q+b+c+d+e) = 0.

For verification: in the trace polynomial of a cyclic product, choose disjoint adjacent matched pairs (each yields q), and at unmatched vertices keep the centered entry doubled. At length five the size-one matchings leave the five cyclic consecutive triples; size-two matchings leave one site. Substitute the leading q in the five-letter word and divide by 2q to obtain the displayed equation. As c,d are nonzero mod q, B=(4be+b+e)/q is integral. In fact B≠0; otherwise (4b+1)(4e+1)=1 would force b=e=0. Divide again by q and complete the product:

    (4Bc+4e+1)(4Bd+4b+1) = 1−4qB².

Thus enumerate only the pairs (b,e) satisfying (4b+1)(4e+1)≡1 mod q. For each, use the signed divisors of 1−4qB² with the displayed ordered congruences and bounds so that c,d are nonzero centered digits. Exclude q+b+c+d+e=0. The scale B is not free; it is determined by the *named* ends. This extends the [divisor-clock dictionary](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md); forgetting the two congruences would make the new factorization much too permissive. For the first witness above, B=19 and the signed factors are −203 and 377.

If N_q is the number of admissible ordered quadruples, the resulting ordered nine-word count is 18 binom(h+1,2) N_q. Indeed the merge into +q has the same ordered triple count as at period seven, and then there are 9 placements and either global sign. The triple's position and its sign are unique: precisely one directed zero-to-zero arc has length two, and the three digits on and alongside it originally sum to ±q. This classifies every nonzero-sum period-nine tie when 4q−1 is prime; for composite 4q−1 it still classifies the two-zero branch reducing to a nonzero length-five word.

## Finite certificate for the first base

The primes less than 53 with 4q−1 prime are 3,5,11,17,41. Looping over b,c,e and solving linearly for d is an equivalent exhaustive test; its denominator is 1 mod 4 and never vanishes. The counts N_q on 3,5,11,17,41,53 are 0,0,0,0,0,20. The witness above also checks the original nine-matrix trace directly as an integer, without factor inference.

```js
function witnesses(q){let h=(q-1)/2,out=[];for(let b=-h;b<=h;b++)if(b)for(let e=-h;e<=h;e++)if(e){let B=(4*b*e+b+e)/q;if(!Number.isInteger(B))continue;for(let c=-h;c<=h;c++)if(c){let d=-((4*b+1)*c+q*(B+1))/(4*B*c+4*e+1);if(Number.isInteger(d)&&d&&Math.abs(d)<=h&&q+b+c+d+e)out.push([b,c,d,e,B,q+b+c+d+e]);}}return out;}
for (const q of [3,5,11,17,41,53]) console.log(q,witnesses(q).length);
```

The [one-middle peeling law](https://github.com/eliottcassidy2000/math/blob/0ed49b0d95af1bc08f83c03be61401c5b69f44e1/research/euler-pascal-odd-period-single-middle-ties.md) reduces by complementary pairs alone. Here a local contraction creates a nonzero multiple of the base and the next comparison keeps both ends, as in the [marked clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The conclusion concerns formal Pascal carry clocks, not prime-gap signs.
