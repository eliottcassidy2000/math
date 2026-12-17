# Every one-extra Pascal quota wall has a 2-adic cutoff

Let Q=2^j≥4, n=Q²+t, and t=mQ+s with 2≤m≤Q−1 and 1≤s≤Q. The optimal two-support sum for the normalized apex-one Pascal collar is 2Q+m+1. The particular pair {Q+1,Q+m} is attainable over every field **exactly when 1≤s≤2^v₂(m)**. This closes all the bands in the [dyadic and three-times-dyadic result](https://github.com/eliottcassidy2000/math/blob/bf40bcee7da81af54e1b607eb92c14a0c733be48/research/gilbreath-one-extra-optimal-quota-dyadic-and-three-times-dyadic.md), without needing the full fixed-budget frontier for arbitrary m.

For Q=16 the band lifetimes for m=2,…,15 are 2,1,4,1,2,1,8,1,2,1,4,1,2,1. This is a local support theorem, not a statement about realizability by consecutive prime gaps.

## Reduction to a marked Boolean cone

Orient by signed inverse so the input has Q+1 coefficients. The full lower Q² cube has at least Q input and Q output sites, by the dyadic support bound. The upper apex cannot cancel: if it did, the only upper coefficient would be −1 at the upper origin, and the upper output would be the lower restriction minus 1. At most Q+m upper-and-lower outputs can then cover at most that many indices among the t upper sites, whereas t>mQ>Q+m. Thus the upper apex survives.

The lower cube must have exactly Q outputs. Otherwise the upper vector has at most m−1 output sites, and its signed inverse has at most Q+1 output sites since its original coefficients are the restricted lower tape plus the at-most-one upper coefficient. The prefix product inequality would force t≤(m−1)(Q+1)<mQ, impossible. Invoke the [first nonproduct threshold](https://github.com/eliottcassidy2000/math/blob/f1c9386729f29d38e25152010abff4dcadebca8d/research/littlewood-gilbreath-pascal-first-nonproduct-minimum-support.md) on the full lower cube: Q+1<3Q/2, so the lower coefficients are the normalized coordinate product over a set S of j bits. In particular they number exactly Q. The one upper coefficient is at address b; it changes the indicator B(x)=1 when x has none of S by adding its coefficient on the up-cone x ⊇ b.

There are at least ceil(t/Q)=m+1 B sites: clear the bits S of each x in the prefix, which maps into the B sites with fibers at most 2^j=Q. To save one output the added coefficient must be −1 and b must be disjoint from S; b=0 would cancel the upper apex. Thus the upper support is the symmetric difference of B with one nonzero cone.

## Why the cone must start exactly at the seam

First dispose of S with no bit below Q. If its smallest selected bit e is Q, the first 2Q sites are already present since t>2Q. On that aligned block, pair every B site with its mate formed by toggling bit Q. Because b is disjoint from S, each pair contributes at least one output regardless of whether b makes the cone active, so this costs Q>m. If e≥2Q, the first min(e,t) sites all belong to B, and a nonzero cone can cancel at most half there (clear any required bit in b to inject the cone into its complement in that prefix). This also exceeds m.

Now let l≥1 be the number of selected low j bits. Divide [0,mQ) into its m complete blocks of length Q. On a block where both B and the cone are nonempty, the cone meets B in exactly 2^(−l) of its sites, because its required bits are disjoint from S. The indicator difference therefore costs at least the original B count, strictly more if l≥2. On a block having no B, any active cone incurs a strictly positive cost too. Since the number B₀ of B sites before mQ is at least m by the clearing map, any witness must have B₀=m, no net increase in that prefix, and zero output on the tail. Moreover B₀ is a multiple of 2^(j−l), so 2^(j−l) divides m.

If l≥2 and b<mQ the block containing b has an active cone and strictly increases the prefix cost, contradiction. If l=1, divisibility forces m=Q/2. Exactly one high block below m is then allowed by the high selected bits, and it is block zero. This forces the high selected bits to be precisely the lowest j−1 high bits: any omitted such bit would give a second allowed block below m. If b<mQ, its high block must be zero to avoid increasing the prefix cost, so b has a nonzero low part. At x=mQ the B indicator is one, while this cone is zero. Again impossible. Thus b≥mQ in both cases.

The B indicator must equal one at x=mQ: otherwise all of its block would be zero and there would be only m B sites in [0,mQ+1), violating the clearing-map bound. Hence the tail can vanish only if b=mQ. Now the cone is exactly one on the whole short tail [mQ,mQ+s), because its high part is fixed and b has low part zero. If e is the smallest selected bit, the initial B run in this block has exactly e sites. Therefore s≤e. The prefix B₀=m is a multiple of e (toggle any of the freely available bits below e in the complete blocks); hence e≤2^v₂(m). This proves necessity.

## Construction and exact replay

Choose e=2^v₂(m) and select j consecutive bits starting with the bit e. The lower product then has Q coefficients and Q outputs. Its upper-sheet B indicator consists of e ones at the beginning of each block of length eQ. Since mQ is a multiple of eQ, the prefix before it contains exactly m ones and the tail begins with e ones. Add the single coefficient −1 at upper address mQ, cancelling the first s≤e sites, affecting nothing earlier. This attains the pair.

I also enumerated every j-bit selected set and disjoint cone corner in the upper cube for Q=4,8,16,32 (all prefix lengths reused incrementally). The maximum admissible s was exactly the low set bit of m in every case.


## Exact witness census

Let v=v₂(m) and a=ceil(log₂ s). With Q+1 coefficients on the input side, the number of normalized witnesses is exactly

    binom(j−a+v, j),

interpreted as zero when the top is smaller than j. To see this, the clearing-map equality B₀=m occurs exactly when all its high selected bits are among the v trailing zero bits of m. Indeed each B-high address below m must have its full fiber below m. If bit b≥v is selected and the bit of m there is one, the fiber containing m crosses the seam by clearing bit b. If bit b≥v is selected and the bit of m there is zero, then b>v, so the b-block containing m is cut at a strictly positive offset. Its origin lies below m and toggling bit b at that origin lands above m. After clearing any other selected bits at these two sites, the same fiber contains a site below m and a site above the prefix cutoff. Conversely if every selected high bit lies below v, toggling any of them preserves the aligned prefix. The bit choices for the lower part are independently restricted to indices a through j−1 by the tail condition s≤e. Thus choose j bits from j−a+v candidates. At least one is low since v<j. Every selection satisfying these inequalities works with the unique coefficient −1 at upper address mQ, and the proof already excluded any other corner.

At the final surviving width s=2^v, there is precisely one normalized witness in the chosen orientation. The reverse orientation gives the same census by signed inverse and does not duplicate the first orientation since m≥2.
