# Exact size-ten menu for eight Gilbreath probes, and polynomial spacing in general

This extends [the sharp fixed no-repeat probe budget](https://github.com/eliottcassidy2000/math/blob/1c36e30fe54cf0153cbf158a3eaf83cc3a6638d1/research/gilbreath-distinct-reset-probes-sharp-fixed-budget.md).
The input is an old edge of n nonnegative integer heights. A probe
starts at one positive integer and reads the whole carry history
under x -> |x-h| at its successive heights h. The menu is {1,...,B}.
Neither the hidden edges nor the menu are required to be prime-realizable.

## 1. The menu of size 10 is optimal

At n=3, correcting two wrong whole-edge reports requires distance 5.
The unbounded optimal bank has eight distinct starts. It attains
distance 5 if and only if each parity class of starts has distinct
unordered sums of two **different** starts. Indeed, by the exact
two-fold fiber test, an equal-sum pair of pairs of distinct starts
is exactly a possible fourfold collision. Distinct pairs with equal
sum cannot share a start. Thus the bounded-menu problem is exactly
two separate integer weak-Sidon packings, one in each parity.

The bank

    (1,2,3,4,5,6,9,10)

works: each parity is a scaled translate of {0,1,2,4}, whose six
unordered distinct-pair sums are 1,2,3,4,5,6. No B<=9 works.
Indeed at B=9 the odd class has five slots and the even class four.
All five odd slots, or all four even slots, contain four equally
spaced starts, which give an equal-sum collision. At most four
odds and three evens can therefore be selected. Using the same check
on the two parity classes at B=10 gives exactly four optimal
eight-start banks: each uses either {0,1,2,4} or {0,2,3,4} in
each five-slot parity class, independently.

## 2. Quadratic scale for three gates

For a desired total of m starts, the interval can be taken to have
size O(m^2) at n=3. Let q be an odd prime of size comparable to
ceil(m/2), at least that large. The integers

    s_x = 2q x + (x^2 mod q),    0<=x<q,

form a Sidon set. The separator 2q prevents a carry between the
two coordinates on taking pair sums. An equality gives the same
sum and sum of squares in F_q and therefore the same product,
as 2 is invertible. The two unordered pairs are then the roots
of the same monic quadratic. Take balanced subsets of
2s_x+1 and 2s_x+2 as the actual starts. This construction uses
positive starts even for x=0.

Conversely, for n=3 and m>=7, a bank attaining the unbounded optimal
distance must avoid a repeated pair sum in each parity. In a class
of size h>=ceil(m/2), the binom(h,2) sums are distinct even integers
between 2 and 2B. Hence B>=binom(h,2). So at three gates the least
menu size for an optimal m-bank is Theta(m^2), not exponential.

## 3. Any fixed number of gates: O_n(m^n), and a quadratic floor

In the signed reverse-carry argument, a forbidden coalescence of
n+1 starts gives a nonzero integer relation on at most n+1 of them
with every coefficient in [-n!,n!]. To construct the bank by
induction, require no such relation, and prescribe balanced parities.
At the i-th choice, a new relation includes its nonzero coefficient
at the new start. Choose its at most n old terms and the finitely many
allowed coefficients; together they forbid at most O_n(i^n)
distinct possible starts. Avoid the i-1 used starts too. There are
enough choices of the prescribed parity in {1,...,C_n m^n},
with C_n independent of m. This still attains the unbounded optimal
distance. For n=1,2 consecutive starts already attain it.

For n>=3 and m>=2n+1, take a parity class of at least ceil(m/2)
starts. If four give an equal-sum collision, they merge in two
folds. Select n-3 further starts of that parity. Repeatedly fold
at an integer midpoint between two remaining current carries until
all n+1 selected starts merge. The common group never splits, so
this uses at most n-3 more folds. The two-fold witness has positive
carry if no more merge is needed; otherwise the last merge of
distinct carries is positive and any surplus folds can be omitted.
The resulting (n+1)-fold collision contradicts the optimal
distance m-n. Thus the largest parity class must still be weak
Sidon and B>=binom(ceil(m/2),2). The bounds do not give the
precise exponent at n>=4.

The shared carrier with the [older tournament-carousel repair](https://github.com/eliottcassidy2000/math/blob/72462bd9afb13c4b86feb598ed25afb91b79bfce/research/punctured-carousel-sidon-parity-packets-for-one-bad-report.md)
is exact at the level of pair-sum uniqueness: a four-name ambiguity
is eliminated by a Sidon condition. It is not a transfer of the arity
or error budget. The carousel uses binary vector labels and also
requires pair-sum Hamming weight; resets use positive integer starts
and impose the condition separately on each start parity.
