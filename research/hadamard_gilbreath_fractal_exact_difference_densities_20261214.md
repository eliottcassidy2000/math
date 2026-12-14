# The base-eight Gilbreath banks have full limiting difference intervals but different finite densities

Use the [signed digit decomposition](https://github.com/eliottcassidy2000/abstract-structures/commit/3083c0d04227e83e2c27f91e4823583573842a83) for the two orders. Let A_k be the reflected (signed) zero-preimage bank, and A_k^+ the actual positive bank. Count distinct half-differences (a−b)/2, not representations.

| Bank | Interlaced order | Sorted order |
|---|---:|---:|
| (A_k−A_k)/2 | 2·8^k−3^k | (4·8^k−5^k)/3 |
| (A_k^+−A_k^+)/2 | 8^k−3^(k−1) | 4·8^(k−1)−5^(k−1) |

In either interpretation the interlaced support fills asymptotically all lattice slots of its hull, while the sorted support fills only 2/3. Nevertheless after scaling by 8^k the limiting half-difference sets are full intervals. The reflected case has [-1,1] for both orders. The positive cases have [-1/2,1/2] and [-3/8,3/8] respectively.

**Carry calculation.** The interlaced half-difference digits are {−7,−5,−4,−3,−2,−1,0,1,2,3,4,5,7}. The sorted digits are {−7,−5,−3,−2,0,2,3,5,7}. For a nonnegative half-difference read its standard base-eight digits from low to high. A chosen signed digit d with incoming carry c is legal if d+c−z is divisible by 8 for the standard digit z; its new carry is (d+c−z)/8. Only carries 0 and −1 can occur. Keep their possible set, with states {0}, {−1}, {0,−1}, and an empty rejecting state. The first state is {0} and the terminal state must contain 0. The transition-count matrices on the three nonempty states are
    interlaced [[2,1,5],[1,2,5],[0,0,8]];
    sorted     [[3,2,2],[2,3,2],[0,0,8]].
Rows count the eight possible standard digits (missing row sum means rejection). After m lower digits the single-carry state counts are (q^m+1)/2 and (q^m−1)/2, with q=3 or 5; the double-carry count is 8^m−3^m or 2(8^m−5^m)/3 respectively. Accepting the first and third states at m=k, then reflecting and subtracting the shared zero, gives the first line of the table.

**Keep the physical positive bank.** Its top original digit must be positive, since smaller digits have total absolute magnitude less than the top scale. Thus on the final half-difference digit the interlaced allowed list is −3,…,3, while sorted allows only −2,0,2. From the three carry states these allow respectively (4,3,4) or (2,1,3) accepted final standard digits. Apply these weights to the m=k−1 counts and reflect to get the second line.

For the limiting claim, each full half-difference digit list has extremes ±7 and successive gaps at most two. The intervals (d+[-1,1])/8 therefore cover [-1,1], with no uncovered interiors; iteration gives the full self-similar interval. The restricted first digit produces the stated intervals for the positive bank by the same overlap check. At finite depth, the carry matrices show why a continuum interval limit does not justify a lattice filling claim.

These are freely constructed driver words, not claims about the density or geometry of prime-gap packets.
