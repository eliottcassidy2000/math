# Odd factors give an online nonbinary zoom lift at raw cap 2B−2

In [Euclid's raw-cap problem](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md), a coarse integer word q_i in [0,B] must be the paired second absolute difference of a raw word in [0,C], with its last duplicate omitted. Let F(B) be the universal raw cap. Then **F(B)≤2B−2 whenever B≥3 has an odd factor greater than one**. In fact a no-lookahead strategy works, keeping the difference within every raw pair equal to B. The method isolates the power-of-two obstruction to this particular pair strategy; it does not exclude other lifts at powers of two or prove the matching unrestricted lower bound.

## Exact cyclic register for a raw pair

Set C=2B−2. Between coarse symbols maintain an ordered raw pair with entries x and x+B in either order, 0≤x≤B−2. Suppose the next label is q. Append a raw pair of the same type, with lower entry x′. The two new second differences are q exactly when the intermediate first difference between the old second entry and the new first entry is B+q or B−q. Hence the possible x′ are precisely the valid representatives
```
x′ ∈ {x+q, x−q} mod B,      x′≠B−1.
```
For example, from increasing (x,x+B) and with y the representative of x+q: if x+q<B use new increasing (y,y+B); otherwise use new decreasing (y+B,y). These give intermediate first difference B−q. For the minus choice, if x≥q use (x−q,x−q+B), giving B+q; if x<q use (x+B−q+B,x+B−q), giving B−q. Reflect raw levels via v↦C−v to handle decreasing current pairs. Conversely the difference condition between endpoints gives the stated residues modulo B, since the members of each pair have one residue. Omit the very last entry to remove the final duplicate.

## Winning region with no lookahead

Write B=2^a m, m odd. If m>1, initialize x=0 and maintain x+1 nonzero mod m. Both choices cannot violate the invariant because their sum is 2(x+1) mod m and two is invertible. In particular the excluded seam x=B−1 never appears. This constructs the raw word online for arbitrary length.

The condition describes exactly the winning states **within the fixed-B pair model**. If x+1 is zero mod m and x is currently allowed, write x+1=mz with 1≤z<2^a. Let the adversary choose q=m·2^v where v is the exact 2-valuation of z. Either admissible sign then raises v₂(z), working modulo 2^a; the zero residue is the forbidden seam. This ends in at most a choices. In particular no fixed-B online state wins when B is a power of two. This is an adaptive obstruction in the restricted model, not an offline obstruction for arbitrary raw pairs.

The pairs run through a modular signed walk that is not the usual pair-*constant* lift. Already B=3 and coarse word 3,2,3,2,3 cannot lift with pair-constant levels at cap four, whereas the pair-gap construction does. With pair-constant levels the length-three move is confined to 0↔3 or 1↔4. Starting just after the first 3, the first 2 then the second 3 forces levels into {0,4}; the next 2 lands at 2, where the final 3 is impossible.

## Replay scope

Literal finite game checks for B=3,…,40 match the exact winning-state description. The proof itself uses no finite cutoff. No claim concerns consecutive prime realization or the leading Gilbreath wall.
