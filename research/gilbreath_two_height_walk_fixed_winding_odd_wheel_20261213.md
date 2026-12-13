# The odd residue wheel is fully movable at fixed winding before sieving

Start with the [two-height cylinder atlas](https://github.com/eliottcassidy2000/math/commit/d55c6dce6f12ef21ddbe139acae95bba79e4981e). Its raw displacement reads the actual height steps, not merely winding. In fact the discrepancy can be classified completely when no arithmetic state is deleted.

Let heights 0,...,C be adjacent at differences a or b, 0<a<b, C≥a+b−1. Put g=gcd(a,b), fix the component r mod g with 0≤r<g, and let M be odd. A step from height h consumes raw displacement 2(h+1). Write
    
    d = gcd(M,g,r+1).

For any base height, the displacement subgroup of **zero-winding closed walks** is exactly d·(Z/MZ). Consequently for every prescribed integer winding w, the displacements of closed walks with that winding are again exactly this subgroup. The same holds for any fixed endpoints and any winding class relative to a reference route. In particular if gcd(M,g)=1 the full odd wheel is reachable at every prescribed winding.

## Backtracks generate exactly the missing information

On edge {h,k}, the immediate backtrack contributes 2(h+k+2). To import that contribution to the base height, travel to the edge, then back. Both closed walks (with and without the extra edge-backtrack) have winding zero. In the finite residue group the zero-winding displacement menu is a subgroup: concatenate walks to add, and realize negatives by repeating a walk until it has the inverse residue. Taking the difference therefore imports the backtrack's raw contribution without retaining its travel cost.

All step contributions are multiples of d. Conversely let D be the gcd of M and all edge-backtrack contributions in the component. Since M is odd, modulo D each edge satisfies h+1≡−(k+1). Along the connected base cycle, the translated heights therefore take at most two values. That cycle contains r,r+g,r+2g because (a+b)/g≥3. In an odd modulus an arithmetic progression of three points can have at most two values only if its step is zero (a repeated first and third would otherwise give nonzero order two). Thus D divides g, all translated heights equal r+1 there, and the edge relation forces D to divide r+1. This proves D=d. Backtracks alone generate the whole subgroup at winding zero. A base cycle supplies any winding w; appending zero-winding walks varies its phase across the entire subgroup. No primeness of M is required.

The result pinpoints what the unit sieve must do: in the primitive component it has to disconnect a phase space which was fully controllable even at a prescribed winding. It is not valid to remove zero or nonunit residue vertices and keep the same connectivity conclusion without more work. The finite-cut theorems use precisely that missing arithmetic restriction.
