# Full mod-four parity-fiber phase on complete and complete-bipartite boards

2026-12-23. Circular pass 20/223. Source [201](https://github.com/anthropics/crypto-notes/tree/main/notes/000201-delsarte-lp-limit), README and bias.tex frequency setup. This is an independent graph parity-fiber histogram theorem, not a Delsarte LP or coding-rate result. The recent mod-four Gauss result gives the magnitude; here the missing phase and the actual residue histogram are explicit.

Let G connected, x a uniform binary edge board with incidence constraint Bx=β, where β has even total parity. Write N=|E| and M(β)=E i^wt(x). Inserting the Fourier projector of the incidence constraints and summing independent edge bits gives
M(β)=2^(-N/2) exp(iπN/4) (1/2) sum_(S subset V) (-1)^(β·1_S) i^(-|δS|).
The factor 1/2 removes the duplicate complementary cuts; the conditional fiber size is 2^(N-|V|+1).

## Complete graph phase
For K_n, n>=3, set w=wt β even and N=binom(n,2). Then if n odd, put ε=+1 for n≡1 mod4, ε=−1 for n≡3 mod4. The exact complex mean is
M(β)=2^(-(N-n+1)/2) exp(iπN/4) (-1)^((n-ε-2w)/4).
For n even, M vanishes except at β=0 or β=1_V; respectively its value is
2^(-N/2+n-2) exp(iπN/4) (1+i^(1-n)),
2^(-N/2+n-2) exp(iπN/4) (1-i^(1-n)).

Proof: put s=|S|, |δS|=s(n-s). For n odd the exponent c=s(n-s) is even, and i^-c=(1−ε i)i^s/2+(1+ε i)(-i)^s/2. The signed binomial sum of i^s is (1+i)^(n-w)(1-i)^w=2^(n/2)exp(iπ(n−2w)/4); its conjugate gives the other term. As w is even, the result is the displayed signed phase. For n even all even s give multiplier 1 and all odd s give i^(1−n); hence the multiplier is a linear combination of the constant and the full parity character. Orthogonality gives precisely the two surviving β values.

Since K_n contains an odd cycle, E (-1)^wt(x)=0 on every incidence fiber (toggle that cycle). Fourier inversion therefore gives the complete histogram:
P(wt x≡j mod4)= (1+2 Re(i^-j M(β)))/4.
For odd n two allowable degree-parity patterns with weights differing by 2 have opposite phase and therefore opposite residue bias, despite equal magnitude. For even n every boundary other than 0 and all-one has exactly uniform weight modulo four.

## Bipartite phase (K_a,b)
Write β_A,β_B on the shores, with weights u,v of equal parity. For a,b>=1 define
A_±=(1±i^-b)^(a-u)(1∓i^-b)^u,
B_±=(1±i^-a)^(b-v)(1∓i^-a)^v.
Then exactly
M(β)=2^(-ab/2-2) exp(iπab/4) [A_+B_+ + A_+B_- + A_-B_+ - A_-B_-].
Proof: a cut with s left and t right vertices has size b s+a t−2st. Split the two independent signed binomial sums according to s,t parity; the interaction is (-1)^(st). Applying their two-point parity projectors gives the four terms above. Unlike a nonbipartite graph, here total edge parity always equals u mod2, so E(-1)^wt=(-1)^u and the histogram is
P(wt x≡j mod4)=[1+(-1)^(j+u)+2 Re(i^-j M)]/4.

In particular on K3,3, M=i^(u mod2)/4 when u-v≡0 mod4, and minus this value otherwise. The two allowed residues therefore have probabilities 5/8 and 3/8, with their order reversed exactly by that named weight-difference bit. Direct enumeration of all 512 edge boards confirmed this formula. On K2,3 the mixed boundaries can be exactly unbiased, while others are completely concentrated on one residue; checked all 64 boards. The explicit shore formula distinguishes K5 versus K3,3 topology beyond the absolute Gauss magnitude.

## Three historical bridges
- [Triangle parity even-cut spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-symmetry/triangle-parity-even-cut-spectrum-and-read-tariff.md): cut characters are the natural Fourier projector, but phases retain an extra signed mark.
- [Square/honeycomb torus quotients](https://github.com/eliottcassidy2000/math/commit/4e324540738c34b98da4cb8cdfda88e27bd847ce): complete graph and complete bipartite carrier have distinct parity structure.
- [Krawtchouk valuation-separated carry sensors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/krawtchouk-valuation-separated-carry-sensors.md): named boundary weights identify the residue direction, not just aggregate detectability.
No claim is made about which distance histograms are realizable by arbitrary codes or about the source's optimal asymptotic LP.
