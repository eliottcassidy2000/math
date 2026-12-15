# The shared Gilbreath carry bank at every dyadic precision

This takes the [one-borrow shared-row calculation](https://github.com/eliottcassidy2000/math/blob/374836938ecc537892a7c99af62d17010808ef14/research/gilbreath_dyadic_mod8_shared_row_one_borrow_20261215.md) to **all** borrows. This prices formal named correction reads, not the distribution of the signs in actual prime rows.

At depth N, for remaining Pascal row u in 0,…,N−1 and B consecutive outputs, a physical correction site x in 0,…,u+B−1 has exact valuation surcharge
```
m(u,x;B) = min { v_2(binomial(u,v)) : max(0,x−B+1)≤v≤min(u,x) }.
```
Indeed each signed correction contributes twice the appropriate Δ^u coefficient. For modulus 2^s with s≥2 the site needs max(0,s−1−m) bits of the unsigned correction. No thinner formal named-site read suffices, since a coefficient of minimum valuation witnesses what the first omitted input bit can change. This doesn't assert that all formal correction variables can vary independently on consecutive prime inputs.

## Exact last modulus that adds physical addresses, for arbitrary widths

For N≥2 and B≥1 the largest surcharge anywhere is
```
D = max(0, floor(log_2(N−1)) − floor(log_2 B)).
```
Every integer surcharge 0 through D occurs. Thus the first modulus at which the physical address bank is complete is exactly 2^(D+2); after that every new bit uses the same bank. The case N=1 has only surcharge zero.

For the upper bound put C=2^floor(log_2 B). If x≥u, the offset u itself belongs and has zero surcharge. If x<u, choose the largest multiple v of C not above x; it is in the window. Subtracting v from u has no borrow in the lower floor(log_2 B) bits. In the remaining high bits the last outgoing borrow is zero, so there are at most D borrows. For sharpness when d≥1 and d≤D take u=2^(floor(log_2 B)+d), x=B. The window is [1,B]. For 1≤v≤B, the valuation is log_2 u−v_2(v), and its minimum is exactly d. Valuation zero is obtained at offset zero.

## Every surcharge, without checking each offset in a window

For B=2^b write u=B h+a and x=B t+r, with low remainders a,r. Write W_e(h,z) for the number of high-bit borrows when subtracting z with incoming borrow e, infinity if z<0 or z+e>h:
```
W_e(h,z)=pop(z)+pop(h−z−e)−pop(h)+e.
```
The window straddles at most two B-blocks. Its prefix in block t contains low offset zero; this gives exactly W_0(h,t) and no low borrow, and no other low choice can improve it (an incoming borrow cannot reduce high borrows). If t≥1 its suffix in block t−1 has low offsets >r. If r<a the suffix contains a, and the optimum there is W_0(h,t−1). Otherwise all offsets in the suffix exceed a and must send a borrow out of the low block. If its last start is bit j, then j is a zero bit of a and the greatest possible low offset with that last start is
```
V_j = B−2^j + (a mod 2^j).
```
At all bits ≥j choose offset ones, starting and then continuing the borrow, and below j choose the exact prefix of a. This realizes the upper bound of V_j: no incoming borrow at j means the lower offset cannot exceed that prefix. It has exactly b−j low borrows. Earlier canceled borrows cannot improve this bound. Therefore in the suffix branch choose the largest zero bit j with V_j>r and charge b−j+W_1(h,t−1), or infinity if none exists. Take the cheaper of the two branches. Aggregation inspects only the breakpoints 0,a,V_j,B within each address block. This is a min-plus calculation on fixed named blocks, not a model of independent prime gaps.

At N=32 the exact surcharge populations are:

| B | surcharge 0, 1, 2, 3, … |
|---:|---|
| 1 | 243,108,90,60,27 |
| 2 | 365,102,66,27 |
| 4 | 516,78,30 |
| 8 | 716,36 |
| 16 | 1008 |
| 32 | 1520 |

So width four at depth 32 needs **30 new addresses** to go from mod 8 to mod 16, alongside extra bits at the previous sites, and none at any modulus thereafter. Checked the block formula against all offsets in all windows on 180,764 sites, through depth 128 across powers-of-two widths up to twice the depth. The proof gives the arbitrary-width saturation threshold, not a statement that the full surcharge histogram has that same two-block formula for arbitrary widths.

The [Witt lifting comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e5de68715a0e0cbd512408d8ee0e20271f917e29/notes/project11-compatible-lift-occupancy-and-postselection-inverse.md) similarly separates an already-output address list from higher digit freedom. Here the two-piece calculation marks exactly which borrow survives the overlap. Neither this formal read budget nor the [hot-collar unique prime completion](https://github.com/eliottcassidy2000/math/blob/0e58acda8eeaf408d38e0a9072b458727010740b/research/gilbreath_ordered_collar_sharp_unique_prime_completion_20261215.md) supplies the law of prime correction signs or the transfer to the prime-2 wall.
