# A fixed Collatz shadow realizes synchronized one-arc drops at two scales

**PROVED.** There is a single positive ordinary $3x+1$ trajectory, six fixed observations on it, a fixed marked site, and a fixed pair of six-site kernels differing by one arc with the following property. For each $n\ge1$ two choices of tail give strong tournament switches
$$
N_n+14\longrightarrow N_n,\qquad 7N_n+14\longrightarrow 7N_n,
\qquad N_n=28{,}201{,}777\cdot 2^n+51{,}765.
$$
In both switches the loss is the product of the same two marked starting-path counts, $2\cdot7$. Both factors are on disjoint, unchanged induced tournaments. The host orders are $n+25$ and $n+28$.

At $n=33$, **all four endpoints have the prescribed arithmetic types**. The integers $p=242{,}251{,}419{,}808{,}221{,}749$, $p+2$ and $p+14$ are prime. The first edit sends the prime $p+14$ to $p$. The second sends $7(p+2)$ to $7p$. The replay proves the three primalities by giving a unit of order $m-1$ modulo each candidate $m$, recursively certifying the prime factors of $m-1$. At $n=3$ the lower prime is already $225{,}665{,}981$. The height identities hold at every index. Infinitude of prime values in the sequence is open.

## The shadow and its marked start

Use the odd-only ordinary map $x\mapsto(3x+1)/2^{v_2(3x+1)}$ and take $x=2^{64}-17$. Its first 35 odd steps shadow five circuits of the negative cycle through $-17$. Modulo $65{,}537$, the six observations every seventh odd step have residues
$$
(65521,61073,49155,29068,29026,19189).
$$
Indeed the displacement starts at one and is multiplied by $3^7/2^{11}=61090$ modulo the clock on each return. Orient $i\to j$ when the forward clock distance lies in $[1,32768]$. With the observation times labeled $0,\ldots,5$, this gives outgoing-row masks $(56,33,3,6,14,28)$. The marked site $r$ is observation zero. The masks completely specify the tournament $V$. Its Hamiltonian path count is $41$, its count of paths starting at $r$ is $7$, and its two-path cover count with a distinguished path ending at $r$ is $49$. The other path in that cover may be empty. [Positive shadow theorem and six-observation construction](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

Append a transitive tail after the other five shadow sites. Tail site $j$, numbered from zero, beats $r$ exactly when bit $j$ of the nonnegative tail word $Y$ is one. Take the tail length to be the bit length of $Y$. A Hamiltonian path starting at $r$ must visit the five shadow sites before entering the tail. Thus its count is still seven, and the original six-site $V$ already supplies the physical right factor.

Take the six-site kernel pair with upper rows $(38,60,24,49,33,4)$ and lower rows $(38,52,24,51,33,4)$, rooted at site 5. Orient all arcs from the kernel to the right board except the arc $r\to5$. The edit reverses kernel arc $1\to3$. The kernel sites $\{0,1,2,4\}$, marked at 1, have exactly two Hamiltonian paths starting at that site. They survive the edit. The common kernel height and two-path starting-cover count are $29,31$. Its Hamiltonian ending count at 5 changes from 9 to 11. The one-arc join formula gives a decrease of $2\cdot7$. [Exact one-arc join](../chanpak_marked_product_switch_20261202/ONE-ARC.md)

For this specific shadow with the root removed, the path count and ordered complementary two-path count are $9,84$. The out-neighbor starting-cover sum and in-neighbor ending sum are $56,5$. The tail transfer gives the lower height
$$P(Y)=2631+4228Y+261F(Y)+116(Y\bmod2).$$
Here $F(0)=0$, $F(2t+1)=F(t)$ and $F(2t)=F(t)+t+(t\bmod2)$. For each positive $Y$ the last tail site beats $r$, $r$ starts a spanning shadow path, and every body site beats every tail site. This makes the enlarged right tournament strong. The strong kernels and the two directions across the join then give strong hosts. [Tail transfer and exact target inverse](../chanpak_absolute_entropy_27_31_33/TAIL.md)

## How the factor seven survives arbitrary growth

Insert $n$ one bits between a high prefix $t$ and the low four bits $0101$. The resulting tail word is
$$
Y_t(n)=16\big((t+1)2^n-1\big)+5.
$$
For $w=(t+1)2^n-1$, repeated odd steps of the recurrence give $F(w)=F(t)$. Four more steps give $F(16w+5)=F(w)+5w+(w\bmod2)+2$. Since $w$ is odd,
$$
P(Y_t(n))=68953(t+1)2^n+261F(t)-44283.
$$
This reduces exact septupling to two integer conditions on the high prefixes. Their incremented values must differ by a factor of seven, and their constant terms must also differ by seven. Take $t=408$ and $t'=2862$. Then $2863=7\cdot409$, $F(408)=368$ and $F(2862)=1558$. The constant terms are $51765$ and $362355=7\cdot51765$. Consequently the two words are $6544\cdot2^n-11$ and $45808\cdot2^n-11$, proving the asserted formulas. The equality rescales both lower heights while the shared endpoint factor fixes the same loss on both boards.

## Finite comparison with bare shadows

**FINITE-EXACT.** Fix the first of six successive observations from a positive $-17$ shadow as the mark. Switching its in-neighbors makes the board transitive with the mark first. The five switch bits in its remaining transitive order determine the rooted isomorphism type. There are at most 32 possibilities. All 32 occur by displacement $130$ and have distinct seven-coordinate tail seeds. The replay follows an actual positive trajectory for one representative of each type. Exactly 27 have a positive marked starting count. The same scope covers any chosen observation as root since the first observation already realizes every rooted locally transitive type. [Signed order of locally transitive boards](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

Enumerate the inherited 26 balanced strong kernel coefficient signatures through order seven and the 23-signature restriction admitting a left factor on an edit-independent induced board. Count distinct eligible primes $p\notin\{2,3,7\}$ with $7p\le10{,}000{,}000$. Require **one common labeled shadow, one common mark and one common positive gap** in every pair. A starting pair has upper endpoints $p,7p$. A landing pair has lower endpoints $p,7p$. Each pair can select its gap. The same-kernel columns also require a common kernel signature, so the same actual kernel may be kept. Both kernel banks give the same counts in this universe.

| Available tail words | Landing pairs | Landing pairs with the same kernel | Starting pairs | Starting pairs with the same kernel |
|---|---:|---:|---:|---:|
| Empty only | 0 | 0 | 0 | 0 |
| All, including the empty word | 63 | 6 | 230 | 16 |

The largest upper endpoint over the entire empty-tail bank is $25{,}575$. Thus the zero counts in its row hold without any prime-size cutoff. The six same-kernel landing primes are $446767,506731,624049,780037,981067,1407547$. The individual lower heights $65537$ and $458759=7\cdot65537$ are absent even from the 26-signature bank. This exclusion concerns the restricted shadow input and tail architecture. For each seed the transfer has $P(Y)\ge P(0)+\beta Y$ with $\beta>0$, which makes the enumeration complete. An empty tail is admitted when the shadow is strong. With positive marked start this is necessary for a strong join, since every shadow site must also reach the sole return arc at the mark.

For a smaller common-kernel example keep the same displacement one and upper and lower kernel rows $(38,60,56,17,33,8)$ and $(38,60,40,17,37,8)$, rooted at 5. The two tail words are $161,1108$. They give $624063\to624049$ and $4368357\to4368343=7\cdot624049$. The unchanged kernel sites $\{0,1,2,3\}$ marked at 1 provide the factor two. Direct subset path counting on the actual enlarged right boards gives $(H,R'_r,S_r)=(9763,13573,7)$ and $(70441,93121,7)$. The lower join formula here is $25H+28R'_r-10S_r$.

Run the standard-library replay in this directory. The census also requires nauty's `gentourng` on the path.

```sh
python3 -B rooted_check.py --literal --census 10000000
```
