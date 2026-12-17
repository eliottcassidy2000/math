# Off the Lucas counting bound, carry incidence is necessary

The [balanced-trie characterization](https://github.com/eliottcassidy2000/math/blob/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd/research/gilbreath-lucas-all-optimal-cyclic-banks-and-forbidden-starts.md) solves exact r-covers with forbidden starts. For minimum **nonuniform** covers, storing just the optimal guaranteed coverage of each child fails, even at depth one.

Split the allowed and selected starts by parity, B=2B₀∪(2B₁+1), and put h_i=1_(B_i)*1_(S′) on the halved cyclic carrier. At a missing lowest bit the two profiles remain separate. At a set lowest bit, the odd and even coverage profiles are respectively h₀(x)+h₁(x) and h₀(x)+h₁(x−1). This is an exact recursive profile rule. The shift in the second formula is the carry. Replacing it by the same x, or just storing both child minima, can lose feasible nonuniform covers.

Example: N=8, depth 1, allowed starts {0,1,3,4,6}. Selecting all five gives coverage (1,2,1,1,2,1,1,1). Each reduced child separately has minimum zero, and the counting bound of four is unattainable: a four-start exact tiling by {0,1} would have to be one parity class, and neither is available.

More generally, for **any** single visible bit d=2^j, the actual minimum with any forbidden starts has a closed form. The translation edges {b,b+d} split into 2^j even cycles if their length N/d≥4 (length two is the two parallel starts for one pair). On each cycle, for r=1:
- If all starts are available, the cost is half the cycle length.
- Otherwise every missing edge separates the available edges into paths. An isolated vertex makes coverage impossible. A path with L consecutive available edges costs ceil((L+1)/2): its endpoints force the first and last edge and the intervening vertices can be covered in pairs.
Sum these costs across the cycles and paths. For r=2, both incident starts at each vertex are mandatory, so only the full start set works; r>2 is impossible. At length two, one available start suffices for r=1 and both are required for r=2, as above. The run formula is an exact O(N) off-bound algorithm for one visible bit, not a solution for multiple visible bits or the actual Gilbreath wall.
