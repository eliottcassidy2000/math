# Exact fault distance with capped rereads in two-depth Rule 90 banks

[Cauchy's adjacent-depth erasure theorem](https://github.com/eliottcassidy2000/math/blob/bc9e4880d9635e438d530a57a1298653cde6acee/research/gilbreath-rule90-adjacent-depth-one-erasure-exact-budget.md) forbids repetition of a physical observable. What changes if one can read each named window at most λ times? At non-dyadic scales there is again a sharp answer, now for *every* attainable fault distance.

Take the binary tape of length 3s+1 with known endpoints and s≥2 not a power of two. Windows may have depth s or s−1, no raw sites. A fixed bank can take up to λ copies of any one observable; each read is a separate reply, so the error budget counts replies, not permanently damaged sensors. Put b=2^popcount(s), j=number of trailing ones in s, and B=b/2^j. For desired **opposite-target Hamming distance** d≥1:
```
d≤2λ:   exact fixed cost = b·d + B·max(0,d−λ).
d>2λ:   impossible even with every read taken λ times.
```
This corrects e arbitrary wrong replies and h erasures exactly when d≥2e+h+1. At λ=1,d=2 the formula recovers the distinct-observable bank; for one wrong reply, λ=1 is impossible and λ=2 already suffices. At scale 21, λ=2 and d=3 require **28** reads, whereas unrestricted repetition needs 24. At λ=2,d=4 the count is 40.

## Reduction and lower bound

Use Cauchy's original shallow coordinates y_0,…,y_(2s+1). At nonpowers of two they are freely assignable even with the original endpoints fixed. Direct shallow-window reads are vertex pins and depth-s windows are adjacent-edge XORs. The target terminal set T consists of the pairs {2a,2a+1} with a a submask of s. Thus |T|=2b and T has B contiguous blocks, each of even size ≥2. For a difference of two tapes, let U be the set of flipped shallow coordinates. The target changes iff |U∩T| is odd, and the answer-vector distance is the prescribed edge multiplicity across the path cut of U plus the multiplicity of pins in U. These distances can be tested on intervals since any U is a disjoint union of separated intervals and if its terminal parity is odd, some interval has odd terminal parity.

Apply distance d to each singleton terminal. Summing the singleton weights over 2b terminals counts each selected edge internal to T twice, and all pins and edges leaving T at most once. Therefore the cost is at least b d plus half the total weight from edges or pins incident to exactly one terminal. At each end of each terminal block, at most λ contributions can come from its single internal path edge. Other contributions must be ≥max(0,d−λ) apiece, and they are counted separately for the two ends of all B blocks. This gives the lower bound. The singleton at the first vertex has just one path edge and one pin, so d≤2λ is necessary.

## Matching construction

For d≤λ, read every canonical adjacent terminal pair edge d times. Any U of odd terminal parity cuts an odd number of these paired edges, so it costs at least d.

For λ<d≤2λ, put h₀=d−λ. In every contiguous terminal block of length 2m set the internal edge multiplicities to λ,h₀,λ,h₀,…,λ in order, and pin both ends with multiplicity h₀. Do not read anything else. In a terminal block an interval with odd cardinality has opposite parity at its two boundaries, so its cut cost is λ+h₀=d; the endpoint pins act as the missing even boundaries. A set with odd terminal parity contains some such interval in some block and all other contributions are nonnegative. The block costs m d+h₀; summing proves optimality. The same argument shows the distance itself is exactly d.

Independently replayed the explicit banks and all odd-interval distances in 2,058 parameter cases at s≤55, λ≤6. This result does not cover permanent common-mode sensor faults, the dyadic endpoint relation, or integer prime differences. With unrestricted repeating the fixed cost is b d, so shallow windows only buy redundancy when repeated reads of each named location are capped.
