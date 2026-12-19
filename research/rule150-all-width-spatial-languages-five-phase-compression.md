# Whole Rule 150 spatial languages at every width: five high phases

Use [the exact singleton three-cell law](https://github.com/eliottcassidy2000/math/blob/b1a1c1947ac539fae7abb4d8ea67bab2a9dadc65/research/gauss-rule150-moving-three-word-language.md) as input to [the joint window digit reduction](https://github.com/eliottcassidy2000/math/blob/7504782f9f361be8121c84016bd976502709526e/research/affine-eca-universal-moving-window-cutoff.md). Let the initial finite seed have diameter D, let k≥1 be the moving window width, and take B to be the least power of two greater than D+k−1. Write t=Bq+s.

The **entire set of width-k words** at time t is determined by s and the singleton's width-three language at time q. In particular at most 5B different whole-row languages occur and every one is seen by row 6B−1. Their exact time frequencies can also be calculated: each phase at each s has density equal to its high-phase density divided by B. In particular each individual whole-language frequency has denominator dividing **24B**. For k≥3, the singleton's high phases can yield aperiodic order despite a linear first-appearance horizon.

## Joint image proof

Use the vector polynomial (X^i P)_(0≤i<k) with F=1+X+X². Fix the low endpoint residue b modulo B and the low time s. Apply the joint Cartier step C_b(QF^a), one pair of binary digits at a time. Since the degree excess above two at least halves at each step, the reduced vector polynomial has degree at most two. Let U0,U1,U2 be its coefficient columns. As the high endpoint varies over all integers, exactly the vectors U0x+U1y+U2z occur, for (x,y,z) in the actual three-cell language of F^q. Negative endpoint indices are allowed, using coefficient zero outside the polynomial. The complete width-k language is the union of these linear images over all b. All images use the **same** high time q and high language. This replays the whole set, not just witnesses for its individual members at potentially different times.

## Exact high-phase table

Encode three-bit words least significant bit first. The five phases follow directly from the linked three-cell law.

| Words | Time condition | First row | Density |
|---|---|---:|---:|
| 0,1,2,4 | q=0 mod 4 | 0 | 1/4 |
| 0,1,3,4,6,7 | q=1 mod 8 | 1 | 1/8 |
| 0,1,2,4,5 | q=2 mod 4 | 2 | 1/4 |
| 0,1,2,3,4,5,6 | q odd, g(q)=0 | 3 | 1/6 |
| 0,1,3,4,5,6,7 | g(q)=1, q≠1 mod 8 | 5 | 5/24 |

Here g(q)=v₂(q+1) mod 2 and its 1-density is 1/3. For every s, compute the five image unions and aggregate identical sets with their exact weights. Their first appearances are obtained by using q=0,1,2,3,5 for the respective phase. This is a temporal frequency of *spatial languages* in an affine automaton; it is not a stationary Rule 30 frequency statement.