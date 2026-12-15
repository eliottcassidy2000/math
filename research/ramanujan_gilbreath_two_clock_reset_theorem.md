# The two-clock reset: exact length and uniqueness

Proof of the clock-merge conjecture from the [finite BFS](https://github.com/eliottcassidy2000/each-problem/commit/6539e4f4e04c3ec5414a7e0e9745dd9debd7ac7f), sharpening the [restricted gcd reset](https://github.com/eliottcassidy2000/math/blob/17815fcee8eaecadf9eaf3dbf30ff7a497626ad5/research/ramanujan_gilbreath_restricted_centers_gcd_reset.md). Use two centers a<b on the full register [0,b]. Divide by gcd(a,b) first; the normalized pair below is coprime. Write words in address application order. The **unique shortest** width-one reset is the sequence of labels on the sorted positive multiples of a and b strictly below ab. Its length is a+b−2. The word is palindromic, since complementing each tick in ab reverses the ticks and keeps their labels. In the original units the target width is gcd(a,b).

## Two independent letter lower bounds

Every fold sends an elementary unit interval to another unit interval, so track the b half-integer midpoints x. A width-one reset sends them all to one midpoint y. On the signed half-integer circle modulo 2b, lift each starting midpoint with either sign. A lifted representative t of the current x is uniquely of the form +x or -x, as x is strictly between 0 and b. An a-step advances the lift by -a when t is +x, and by +a when it is -x; the resulting lift represents a sign of |x-a|. A b-step always adds b modulo 2b. Thus a word with k letters a and l letters b can send all 2b signed start residues to ±y only if
```
{ ±y - l b - s a : s=-k,-k+2,...,k } (mod 2b)
```
covers the entire signed circle. Therefore k>=b-1. For the other bound work modulo 2a, and expand x↦±(x-c) along the actual trajectory on the line: each a-step contributes a modulo 2a regardless of sign; the b-steps contribute s b with s=-l,-l+2,...,l. This gives at most 2(l+1) possible signed starts modulo 2a, but the original signed midpoints already cover all 2a residues. Hence l>=a-1. These bounds price each letter separately.

## Construction by Euclidean substitution

For a=1, use b-1 copies of 1. Otherwise write b=q a+r with 0<r<a. The prefix of q a-folds takes [0,b] onto [0,a]. On this interval, one b-fold followed by q a-folds realizes exactly the r-fold: subtract a successively from b-x, taking the final absolute value at the crossing. Replace each r letter of the recursively constructed (r,a) word by this block and leave each a unchanged. The resulting counts are b-1 a-letters and a-1 b-letters. It is the sorted clock word: before the j-th b tick there are floor(jb/a)=jq+floor(jr/a) a ticks. Delete the initial q a's and the q immediately after each b; the extra a ticks are exactly those in the (r,a) merge when each b occurrence is relabelled r. This also follows from the differences of the displayed floor formula.

## Equality forces the clock order

In a shortest word k=b-1, l=a-1. The set of 2b signed starting residues in the lower bound consists of 2b distinct terms: for either sign, the step 2a gives all b residues of its half-integer parity class, and the terms for opposite signs lie in opposite classes since 2y is odd. Consequently **both** inverse candidates with s=k are realized, one ending at +y and one at -y, each with every a-step advancing its lift by +a. Immediately before an a-letter, let r be the number of a-letters still to be applied including it, and s the number of b-letters still to be applied. Both lifted positions
```
±y - D   mod 2b,     D=r a+s b,
```
must lie in (b,2b), the negative half. Equivalently D+y and D-y mod 2b must both be in (0,b). If y<b/2, this forces D mod 2b in (0,b); if y>b/2, it forces it in (b,2b); at equality the simultaneous condition is impossible. (Intersect the two shifted semicircles.)

A shortest word can neither start nor end with b (full-interval reflection at the start, width-preserving reflection at the end), nor contain consecutive b's (their square is identity). At the last a, D=a lies in (0,b), so y<b/2 and throughout the word floor(D/b) is even. It follows that s≡floor(ra/b) mod 2 before each a. Starting with r=1,s=0 at the last a, increase r while going backwards. Both s and floor(ra/b) increase by 0 or 1 at each step, and their parities agree. Thus s=floor(ra/b) at every a. That is exactly the b-tick count in the reversed clock word, which determines every b position. This proves uniqueness.

## Replay

The Euclidean substitution and sorted tick generators agree, and the resulting address interval is [0,1], for all 27,397 coprime pairs up to b=300. The proof applies to a controlled bounded reflection register, not to the order of fold centers on the actual-prime edge.
