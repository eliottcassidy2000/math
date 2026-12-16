# Prime-power Pascal strips have a linear label alphabet

Extends the [binary strip bound](https://github.com/eliottcassidy2000/math/blob/ea4b930936425b1f74de796d70e23fda2c6a57e0/research/gilbreath-joint-apex-pool-scaling-fractal-width.md): on any fixed Pascal jump row (1-x)(1+x)^m mod 2^a, the number of distinct length-k consecutive charge vectors (including zero extension) is O_a(k), uniformly in m.

Let L be the least power of two >=k and h=2^(a-1). Write m=Lh u+v with 0<=v<Lh. In the indicated modulus, repeated squaring from (1+x)^L ≡ 1+x^L mod 2 gives

    (1-x)(1+x)^m = [(1-x)(1+x)^v] (1+x^L)^(hu).

Split the bracket into length-L polynomial blocks. Its degree is at most Lh; hence there are at most h+1 block templates, including a possible final singleton. Every block of the full row is a linear combination of those templates over Z/2^a. A length-k window meets at most two blocks, so at most L*(2^a)^(2(h+1)) distinct labels can occur.

For the noiseless joint residue bank, group identical labels in packets of their additive order (at most 2^a), using one less edge than the packet size, and pool residual labels together. The number of residual addresses is O_a(k); no claim that packet costs are sharp at higher precision.

More explicitly, if n_v copies of label v are present and d_v is its additive order, the cost is at most sum_v [n_v-floor(n_v/d_v)]; when residual vertices are nonempty it is at most that expression minus one. The residual labels sum to zero since complete packets do. In the binary case this recovers the earlier near-half count; in higher precision opposite-label pairing or smaller mixed zero-sum packets can improve it. The result replaces an exponential-in-width alphabet by a uniform linear one, not the missing prime height estimate.
