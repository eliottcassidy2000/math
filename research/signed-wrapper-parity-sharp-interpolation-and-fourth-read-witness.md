# Parity-sharpened signed-wrapper interpolation budget and a realized fourth-read obstruction
2026-12-27. Refines the complete one-variable signed-wrapper register of the seven founder and the ten-site two-step separation [minimum two-step witness](https://github.com/eliottcassidy2000/math/blob/557108dccaf63067bb992f782ef5647307bed964/research/seven-wrapper-two-step-signed-cycle-minimum.md). Primary cycle-pack color identity [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).

## 1. Exact formal polynomial space on the measured line
For an n-site tournament let K(x,z)=Σ odd-disjoint-packs x^{#cycles} z^{#uncovered vertices}. Every monomial x^a z^b has 3a+b≤n and a+b≡n mod2 (each odd cycle uses an odd number of vertices); the only term with a=0 is z^n. Full color polynomial is K(2z,z). Repeated negative-cycle evaluations of the sole-exit seven wrapper are the line register G(z)=K(2z−4,z); signed read k=0,1,... is I_{wrapper^k}(-2)=G_k(1). The wrapper is tridiagonal on G: G_new(z) is a known linear combination of G(z+1),G(z),G(z−1). At z=2 the lower shift vanishes and G(2)=2^n is fixed. The lower-shift coefficient is nonzero for integer z≤1 (see direct first three checks below and the general exterior polynomial). Therefore the first m signed reads are equivalent to the G values at 1,0,−1,...,2−m once n is fixed. All statements about number of reads mean this sequential chain.

For two n-site boards with equal full F, let D=K_A−K_B. Since D(0,z)=D(2z,z)=0, D=x(x−2z)E for a polynomial E. Weighted degree with wt(x)=3,wt(z)=1 gives deg_w E≤d=n−6 because weighted leading terms multiply and deg_w[x(x−2z)]=6. Also E(−x,−z)=(−1)^n E(x,z) because the factor is even. On the measured line,
D(2z−4,z)=−4(2z−4) e(z), e(z)=E(2z−4,z).
For monomial x^a z^b in E, 3a+b≤d, a+b≡d mod2. If a=0, the degree b has parity d; if a≥1, the substituted degree ≤a+b≤d−2. Therefore e always has degree ≤d and its z^(d−1) coefficient is zero. More fully, same-parity powers ≤d and opposite-parity powers ≤d−3 are allowed, and EVERY such formal monomial is attained: for same parity use E=z^j; for opposite parity j≤d−3 use E=−(x−2z)z^j/4. Thus for d≥1 the image is exactly the d-dimensional real vector space of degree≤d polynomials missing the penultimate coefficient (d=0 constants). Clearing denominators gives integer formal witnesses; the formal space is not an assertion of tournament realizability.

## 2. Optimal sequential formal read budget
All sampled nodes z≤1 have nonzero factor −4(2z−4). Suppose e vanishes at d distinct nodes. If it is nonzero, it must be proportional to their monic product and have degree exactly d, so its missing penultimate coefficient forces their sum to be zero. The first d nodes are 1,0,−1,...,2−d and sum to d(3−d)/2. Hence for d≥1, d nodes suffice unless d=3, in which case the nonzero e=z(z²−1) fools all three and the fourth node −2 is required. For d=0 use one node. Fewer than d nodes cannot distinguish the d-dimensional formal space. Thus the exact universal sequential **formal** budget (and sufficiency for realized tournaments) is:
n<6: no signed read required (D=0 already);
n=6:1; n=7:1; n=8:2; n=9:4; n≥10:n−6.
This saves a further read compared with the ordinary n−5 degree bound, except for the exceptional n=9 symmetry and n=6 constant. It reconstructs G, not necessarily K when n≥12.
Indeed color plus G implies D divisible also by (x−2z−4) and (x−2z+4) by parity. The joint formal null space consists precisely of multiples
x(x−2z)((x−2z)^2−16) J(x,z),
with wt J≤n−12 and J parity n. Thus K is recovered through n=11. More generally with s distinct nonzero parallel line pairs x−2z=±a_i plus the color line, the kernel is x(x−2z)Π_i((x−2z)^2−a_i²)J and vanishes if n<6(s+1). This is a formal interpolation target, not a construction of all those additional physical observers.

## 3. Genuine order-nine sharpness and third-wrapper gap
Use the strong nine-site marginal twins (first minus second) with masks
A=[4,17,26,35,105,391,47,351,95],
B=[4,9,74,49,391,23,59,367,111].
They have equal F=q^9+30q^7+186q^5+232q^3+26q and I=1+141x+48x². Their unequal joint odd-cycle pack difference in unused-vertex coordinates is exactly
D(x,z)=2xz^4−2xz²−x²z³+x²z = −x(x−2z)z(z²−1).
These coefficients follow from literal directed cycle counts (15,47,66,13) minus (15,45,68,13) and the two-cycle counts (23,25) minus (24,24). Thus e=−z(z²−1). G differences at z=2,1,0,−1 are all zero; at z=−2 the difference is +192. This is an actual strong tournament realization of the formal exceptional n=9 obstruction. All F values and I remain equal; no single- or double-wrapped negative observation separates. The first distinction is the THIRD wrapper iteration (fourth signed read including k=0).

For the exact signed gap, take the original seven founder exterior W=[678,160,1018,1011,995,960,899,768,515] AND each mask with 511, u=1 sole exit. Let E_W(x,z), O_W(x,z)=Σ over even/odd exterior subsets S containing u with |S|≥2 of number of Hamilton paths on S starting u times K_{W\S}(x,z). The requirement |S|≥2 ensures the path ends at a vertex returning to the module. A crossing odd cycle makes one visit to the module. The two signed sums of a nonempty module path subset with pack complement are K_B(x±2,z±1) minus K_B(x,z). Split by parity of S: the lower-shift coefficient is x(O_W−E_W)/2. The exterior-only term and the middle/upper shift contribute no earlier difference while all preceding G nodes agree. Direct exact cycle subset recursion (below) gives:
z=1,x=−2: E_W=−32,O_W=−12, lower c_1=−20;
z=0,x=−4: E_W=−16,O_W=6, lower c_0=−44;
z=−1,x=−6: E_W=−280,O_W=212, lower c_−1=−1476.
Therefore signed I difference after three wrappers is
192·(−20)·(−44)·(−1476)= **−249,384,960**.
No huge expanded board enumeration. This matches the sequential formal bound in actual strong order nine. At order eight the known joint-marginal twins differ by −x(x−2z)(z²−1), so G(1)=0 difference but G(0)=16, realizing need for two reads there. No claim of actual sharpness at every n≥10.

## 4. Exact replay
Calculate number cyc[U] of directed odd cycles on each subset U by Hamilton path subset DP rooted at its least vertex, closing at the root. For each x,z use K[0]=1 and K[S]=zK[S\{v}]+xΣ_{U⊆S containing v} cyc[U]K[S\U], v least site. This counts every pack once by its status at v. Exterior q(S,u) is the path DP rooted at u without closure. Independently evaluated the two nine-site boards at z=2,1,0,−1,−2 on x=2z−4; exact differences (0,0,0,0,192). Computed all three exterior shifts in signed integers. This is not a sampled interpolation assertion.

## Archive lenses
[Finite gaps](https://github.com/eliottcassidy2000/math/commit/0d181b43d51f4d5f9031045961a41beca6bf8151) keeps literal node positions; [shifted basis](https://github.com/eliottcassidy2000/math/commit/a1726ae866e7a4cd0ab333cd6e79ba5476029d64) divides out common observed lines; [eight-site joint marginal collision](https://github.com/eliottcassidy2000/each-problem/commit/a98b8b9beab45568fdbe0632dbc3c41a0d42b04b) provides exact shape; [guarded strong full-pack twins](https://github.com/eliottcassidy2000/math/commit/ea3b8b0e09c4b3a3c5446ca53568102725bce7d9) show even complete K is not a tournament invariant that identifies the board; [adjacent-descent translation](https://github.com/eliottcassidy2000/translations/commit/27e3536965a0c5a833f81b1abe92c3dbd602bb4e) preserves named path slots. The distinction between formal dimension and realized collision is essential. 
Open: realize order-12 kernel of all repeated signed reads and color, or obtain physical probes of extra parallel lines. No claim that the interpolating wrapper determines arbitrary tournaments or proves any main conjecture.
