# An actual balanced depth-nine cap cone attains factor four

The [known upper bound](https://github.com/eliottcassidy2000/math/blob/f34e67517c5d7a72dba00a70fa50c66c0adf290d/research/gilbreath-depth-nine-partial-cap-bits-bound-ten.md) for the smaller endpoint distance divided by the apex deficit is 10 at depth nine. This is an explicit **lower** witness, rather than a formal loss vector in a ledger.

Use cap 9 and the base row (4,7,1,9,0,9,9,9,8,5). Its complete triangle is
```
4 7 1 9 0 9 9 9 8 5
 3 6 8 9 9 0 0 1 3
  3 2 1 0 9 0 1 2
   1 1 1 9 9 1 1
    0 0 8 0 8 0
     0 8 8 8 8
      8 0 0 0
       8 0 0
        8 0
         8
```
The nearer-extreme distances at both endpoints are 4 and the deficit is 1. Scaling all entries gives that factor for every positive real cap. At cap 9 itself this is optimal among integer boards, simply because a nonzero integer deficit is at least 1 and a distance is at most 4. This does not assert the optimum when the cap is unrestricted.

The construction is a [first-hit cone](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) read in reverse: row five is (0,8,8,8,8), so all subsequent readings are cap-minus-one at the marked end with zero neighbors. The two ramps on row two meet a central 9 and fold into nearly constant spans, rather than using the one-endpoint [Newton witness](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md). Several earlier differences tie, so a real witness can occupy several marked path charts. The unrestricted real optimum is now bracketed between 4 and 10 by these results. No assertion about consecutive prime gaps.
