# The binary +1 budget holds through edge distance seven

For binary backgrounds of range R and one spike at distance at most seven from an edge, the full depth-d cone follows its assigned affine Rule 90 chart whenever **H≥(d+1)R**. This extends the [certificate through distance four](https://github.com/eliottcassidy2000/math/blob/ab9f80616a6ca2d9935ef19fc7f3e1b6126bb5f7/research/gilbreath-single-spike-third-fourth-edge-linear-budget.md). The existing depth-12 witness at distance four shows the additive one is needed in a bound uniform across this enlarged class. No claim is made for arbitrary real backgrounds in distances five through seven. The [new arbitrary-real improvement at distance four](https://github.com/eliottcassidy2000/math/blob/630c88763958318e7cc6a30ffce23cca08bd46f7/research/gilbreath-fourth-edge-real-amplitude-plus-four.md) is separate.

Reflect if needed, normalize R=1, and use the common boundary live intercept r_t, with r_(t+1)=r_t−h_t. The input h_t is binary because the unspiked background is binary. The certificate allows *every* binary h_t and does not require any assumption about its independence. Column q has slope one exactly when all set bits of q are set in t. Write its intercept as s r_t+e. At equal slopes, the new e is the absolute difference; at unequal slopes, subtract the flat e from the live e and add h_t. Column zero always has relative e=0.

## Eight-step invariant

At t divisible by eight, all seven affected columns except the boundary are flat. Use the state
`(f,g,w,x,f',g',w')`,
where both triples are in the 12-element box {0,1}×{0,1,2}×{0,1}. Only x (column four) is allowed unbounded. The initial states have g,g'≤1 and x≤1. For every state in the 144-element small box and each eight-bit input trace the replay checks:

1. For x=0,…,15, the return stays inside the small box, with its new x and the worst live debt in the block recorded.
2. For **all x≥16**, each intermediate coordinate is an affine function of x. This is verified by keeping its slope and intercept and checking every absolute-value branch on the entire half-line x≥16. In the return, the only nonzero slope is +1 at column four, so the new x is x+Δ for an integer Δ depending on the small state and input. In each live position the slope of its relative intercept is 0 or −1.

This replaces an unbounded state search by a proven affine stratum. A large return can cross to x<16, and such exits are explicitly checked.

## Deficit bookkeeping

Track the exact cumulative deficit δ_t=t−Σ_(q<t)h_q. A live debt minus its time index is bounded by −δ_t−e_t. For a small x, a smaller δ_t is worse; store a lower bound on δ_t for each small state and value of x. For a large x, store an upper bound on x−δ_t for each small state. The two allowed live slopes make these sufficient: a slope-zero debt uses δ_t≥max(0,16−upper), and a slope-minus-one relative intercept gives a debt depending on the retained x−δ_t. At a large-to-small return check each integer x≥16 with x+Δ<16 and use δ_t≥max(0,x−upper). A large-to-large return updates the upper bound by Δ plus the sum of h in the block minus eight.

The [exact replay](https://github.com/eliottcassidy2000/math/blob/022cbab1be1622877dda0304b0205d0bd613ab60/research/gilbreath-single-spike-seven-edge-binary-certificate.js) closes this invariant in eight sweeps and checks that every internal live debt exceeds its time index by at most **one**. A partial last block embeds in a whole block; unaffected columns stay within the original range. This is not an extrapolation from a finite depth census, and does not control a spike whose edge distance grows beyond seven.
