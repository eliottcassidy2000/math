# The even-stride boundary of the two-width prime argument

[Hardy's antidifference proof](https://github.com/eliottcassidy2000/math/blob/f739f7a24ebe1f903c62b3d2103522833a33dee7/research/hardy-gilbreath-two-dyadic-widths-all-odd-strides.md) forces prime parity recurrence on every odd stride using two scales. For either basic character it also works at even stride with v₂(m)≤2. The product character does not have that extension from monochromatic strings alone. The cutoffs are exact in the sense that above them there are synthetic tapes with arbitrary long monochromatic runs of both bits, yet the character stays plus on one marked phase at every compatible dyadic width.

Let m=2^v m_o with m_o odd, n≥8 dyadic and divisible by 2^v. Let h=ord_(m_o)(2) if m_o>1 and h=1 otherwise. On actual odd primes let b be the residue bit, and choose Y with (1+S)^e Y=b, where e=4 for a basic character and e=3 for the product. As in Hardy, each dyadic N has exponent Y(i)+Y(i+N), with the fixed initial shift for the second basic character absorbed into b. If the two widths n and 2^h n are both eventually plus on phase a modulo m, Y is eventually periodic on phase a+n with period T=(2^h−1)n, a multiple of m.

For e=4, on a long constant-b interval the identity is especially direct:
```
Y(i)+Y(i+4)=b_i,       Y(i)+Y(i+8)=0
```
throughout its interior. The long interval therefore has an eight-periodic signature. If v≤2, the sampled phase a+n intersects both residues r and r+4 modulo 8 for any r compatible modulo gcd(m,8). Fix representatives of those residues modulo T in that phase; this is possible because 8 divides T. On every sufficiently long, sufficiently late constant-b interval the same two sampled Y values determine b by their XOR. Shiu gives both b values on arbitrarily late intervals, contradiction. Thus at least one of the two widths sees minus infinitely often on each marked phase. This uses a pair of residues, not the whole eight-periodic signature.

## Synthetic obstruction at larger 2-adic strides

Here assume v≥3 if e=4, or v≥1 if e=3, and take n divisible by 2^v as above. We may prescribe Y first and set b=(1+S)^eY. Alternate arbitrarily long intervals carrying the following two signs of b:
- For a zero block take Y identically zero.
- For an e=4 one block take an eight-periodic Y with Y(i+4)=1+Y(i) and Y zero on residue a modulo 8. This is possible because the two paired residues are distinct.
- For an e=3 one block take a four-periodic Y with a single one at a residue not congruent to a modulo gcd(4,m). Its third difference is constant one, since (1+S)^3=1+S+S²+S³.

In every block Y is zero at all ranks congruent to a modulo 2^v; concatenate the profiles using their global residue coordinates so that this remains true even across joins. Each long interval has the desired constant b away from a fixed fringe. Every compatible dyadic N is divisible by 2^v, so Y(i)=Y(i+N)=0 at all starts i≡a mod m. Thus all those widths lock simultaneously on the marked phase. These are traces on unrestricted sign tapes, not a construction of consecutive primes. They explain why for the product character even one factor of two in the stride demands an additional prime input if one wants this same conclusion from the proof.
