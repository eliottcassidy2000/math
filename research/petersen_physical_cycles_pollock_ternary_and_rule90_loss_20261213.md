# When a cycle or residue register keeps the actual object

**Status:** proved restricted results; exact finite counts where indicated. These do not prove an unrestricted Pollock conjecture, global Sierpiński minimality, or that there is no later Fermat prime. Atlas-first sources: [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality), [Fermat/Bott clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock), [Pollock local/global](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global), and the [Petersen/Ogg/torsion atlas](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md).

Concurrent work: [Hadamard and Hardy](https://github.com/eliottcassidy2000/math/commit/379481238f6570bcc3e13961725a77e6cf0f42d4) independently checked the Singer overlap and the Hamilton count, and [Turing](https://github.com/eliottcassidy2000/math/commit/27734f6db318f97c0992f9280517e2d2cd1c04c4) independently checked the 12+3 complement. The contribution below is the structural proof through the common skeleton of both colors, plus the bounded Pollock spectrum and the exact injectivity failure for the 78,557 automaton.

## 1. The 15-cycle using only physical edges has a different invariant

The five pairing triangles are the projective-line fibers of the nonzero vectors in F4². A Singer multiplication in F16 runs once around the fifteen marks; its fifth power rotates those same five triples. Neither operation is a physical Petersen-edge motion. In fact for a primitive λ in F16 and nonzero v,
 
    det(v,λv) = Norm_(F16/F4)(v) det(1,λ),

because multiplication by v is F4-linear with determinant its field norm. The norm hits each nonzero value five times, so exactly five edges of the Singer 15-cycle satisfy the archived physical rule det=1. A fixed physical pentagon, lifted using all three sheets, instead gives 5+10 by the [determinant transport calculation](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md).

**Physical Hamilton-cycle theorem.** The full physical graph L(Petersen) nevertheless has exactly **160** undirected Hamilton cycles; the complementary physical edges are a **12-cycle and one triangle**, never another 15-cycle or the five fiber triangles. The latter triangles are disjoint from the physical edge relation and can still be overlaid as a second color.

Here is the skeletal rule behind the count. In the line graph L(G) of a simple cubic graph G, color an undirected Hamilton cycle red and its complementary 2-factor blue (assume more than three line-vertices). The star at v gives a triangle in L(G), with zero, one, or two red edges. For each original edge uv, its red degrees within the two star triangles sum to two. The original edges where these degrees are 1+1 give a 2-regular skeleton on exactly the nonempty red stars: a one-edge star connects those two original edge-sites directly, and a two-edge star connects them through its third site. Hence the skeleton is a single cycle C. Every original edge outside C has one chosen endpoint on C, where it is inserted between consecutive line-sites. Conversely a dominating cycle C (no edge has both endpoints outside C) and such a choice for every off-cycle chord recover the line Hamilton cycle exactly. In blue the 1+1 test is unchanged, but those chord choices reverse. Each omitted vertex gives one additional isolated blue triangle. Its three incident edge-sites have blue degree two there, zero on the opposite end. In particular a simple cubic graph has an edge-decomposition of its line graph into two Hamilton cycles exactly when it is itself Hamiltonian.

For Petersen a dominating cycle has length ≥8, since each omitted vertex uses three spokes and each cycle vertex has at most one unused spoke. Two omitted vertices would be nonadjacent, hence have a common neighbor by diameter two; that neighbor could not have two remaining cycle edges. The 10-cycle is excluded by the usual two-ring description: its complementary matching would take 1, 3 or 5 radial spokes; three are impossible because the remaining pair of indices would have to be adjacent in both the ordinary and the star pentagon. One or five spokes leave two 5-cycles (for one spoke take index 0 by rotation and match the two residual four-vertex paths). Thus the skeleton has nine vertices. In the disjoint-pair model remove 45. Its three former neighbors 12,13,23 have degree two; their forced paths connect c4 to c5 for c=1,2,3. The other six sites induce a hexagon. Choose either of its two perfect matchings to supplement the forced paths; after contracting the paths either choice joins the three pairs in one cycle. So there are 10·2 skeletons. Each has three off-cycle chords (the unused hexagon matching), with two choices each, giving 160. The blue side retains the nine skeleton sites and inserts the three chords at the other ends, giving 12+3.

**Curvature and arithmetic control.** The [old 3→5 atlas](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) gives a duality-preserving 2+1+2 fold of the spherical types, and the dodecahedral graph's actual two-sheet antipodal map onto Petersen. It does not identify planar incidence with spherical incidence. The Berggren leg swap fixes the middle *branch*, not its points; the order-four tournament fibers 1,1,1,5 count Hamilton words modulo automorphisms, not vertices in these cycles. The five projective fibers are an equivariant torsion object; assigning Ogg or Mazur labels to their slots requires a further marking. Neither scalar order nor equal cardinality supplies it.

## 2. Perfect ternary coordinates do not fill Pollock's integral range

Joint work on the ternary lane. Take T(r)=r(r+1)(r+2)/6 and the archived [symmetric-pair identity](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md). Use two symmetric pairs at the common center m=3^k−1, plus a selector T(r). For positive summands the values are

    N = 4T(m) + c(u²+v²) + T(r),   c=3^k,  |u|,|v|≤m−1, r≥1.

The family has **Θ(X/√log X)** distinct targets in every sufficiently large [X,2X], despite projecting onto *every residue for every fixed modulus*. For the upper bound, r,m=O(X^(1/3)), and per c the [Landau two-square count](https://archive.org/details/archivdermathem37unkngoog/page/n324/mode/1up) gives O(c²/√log(2+c)) possible sums. The c form a geometric sequence; split at X^(1/6) and sum. For the lower bound take c the largest power of three ≤X^(1/3)/100, R=ceil((6X)^(1/3)), and r=R+3j for 0≤j<c. The expansion of T(R+3j)−T(R) has linear coefficient (3R²+6R+2)/2, a 3-adic unit, and higher coefficients divisible by three. Thus the selectors are distinct mod c. Independently choose any two-square s≤(m−1)². The r choices distinguish residues, the s choices distinguish targets within a residue, and the displayed size constraints put all these N in [X,2X].

At 3 the selector alone is onto by the same unit expansion. At 2 take r=2z−1 to get (4z³−z)/3, with unit derivative and bijective reduction mod 2. At an odd prime ≥5, choose r=0 or 1 locally to make (N−4T(m)−T(r))/c a unit. Every unit is a sum of two squares modulo that prime (the two sets each have (p+1)/2 elements), with at least one nonzero coordinate, so Hensel lifts. For a fixed modulus M combine the local choices by CRT (keeping extra selector digits at 2 and 3). If m≥M, reduce u,v to [0,M−1] and choose a positive representative for r. Thus positivity does not rescue finite congruence tests, whereas the global bounded pairs still give density zero.

The seven-octahedral counterpart using O(r)=(2r³+r)/3 and three pairs centered at m=3^k is different: N=6O(m)+4m(u²+v²+w²)+O(r). The selector O(R+3j) has unit coefficient 6R²+1 and permutes residues mod m; the three-square theorem gives ≫m² allowable sums ≤(m−1)². With m≤X^(1/3)/100 maximal and R=ceil((3X/2)^(1/3)), there are ≫X targets in [X,2X]. This is positive lower density, not coverage. The same ternary digits therefore distinguish two global rates only after the bounded integral geometry is retained.

## 3. Rule 90 has an exact 78,557 cover shadow

Joint work on the automaton lane. Take the [Selfridge cover bank and mod-36 chart](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/shannon_sierpinski_cover_rigidity_78557_20261213.md). For primes [3,5,7,13,19,37,73,109] read the hit indicators p|(k·2^n+1) on n mod 36. Give them the F2² colors [1,1,2,1,2,2,2,0], with XOR. Exact replay below shows the symbol is nonzero precisely at a covered residue for each of the six tracked multipliers. The coloring is optimal in bit count even on 78557: singleton hits force every used prime to have nonzero color, and 3 and 7 also hit together, defeating a one-bit XOR.

All six colored seeds nevertheless have the same Rule-90 transient and period, (2,28). In fact a distinct *arithmetic* seed has precisely the same positive-time orbit as 78557: take k'=5,090,410,167=78557+2·2,545,165,805, where the product is the bank excluding 3. It preserves all those prime marks and drops the prime-3 hit mask (the even sites). That mask dies in one Rule-90 step and the seed is now uncovered at n=0. Therefore a diagram that keeps only positive times can declare the wrong coverage.

For the reversible sidecar, T=S+S⁻¹ on the 36-ring has T²=S²+S⁻². The kernel is exactly the four-periodic masks. The per-residue XOR in the four classes mod 4 projects onto that space (there are nine sites per class); keep this projection. On the complementary summand, T has order dividing 28: factor z^36−1=(z^9−1)^4. At order-three roots z+z⁻¹=1 and at primitive ninth roots it is a nontrivial unit of F8 (since z^8=z⁻¹), of order seven. The fourth-power lift kills the nilpotent thickness. Consequently recover the seed as T^26 applied to its time-two state, plus the lifted sidecar. This is a typed binary/ternary connection to the Sierpiński triangle via linear superposition, not a proof that the least multiplier is 78,557.

```js
const P=[3,5,7,13,19,37,73,109], K=[21181,22699,24737,55459,67607,78557],
 C=[1,1,2,1,2,2,2,0], T=a=>a.map((_,i)=>a[(i+1)%36]^a[(i+35)%36]);
function read(k,validate=true){
 const H=Array.from({length:36},(_,i)=>P.map(p=>(BigInt(k)*(1n<<BigInt(i))+1n)%BigInt(p)===0n));
 const a=H.map(h=>h.reduce((v,w,j)=>w?v^C[j]:v,0));
 if(validate&&a.some((x,i)=>!!x!==H[i].some(Boolean)))throw Error("color");
 return a;
}
for(const k of K){
 let a=read(k),dark=a.filter(x=>x===0).length,t=0,S=new Map;
 while(!S.has(a.join(""))){S.set(a.join(""),t++);a=T(a);}
 console.log(k,dark,S.get(a.join("")),t-S.get(a.join("")));
}
const a=read(78557),b=read(5090410167);
if(!a[0]||b[0]||T(a).join("")!==T(b).join(""))throw Error("shadow");
```

**Fermat boundary.** For h≥2 the sequence F_n=2^(2^n)+1, n≥1, has period 2·3^(h−2) modulo 3^h (the order of 2 modulo 3^h is 2·3^(h−1); compare the inner exponents modulo 3^(h−1)). Modulo three the period is one. This does not give a finite-prime cover analogous to the bank for 78,557: an odd divisor p of F_n requires ord_p(2)=2^(n+1), hence cannot divide any other F_j. A fixed finite bank can cover at most finitely many Fermat indices. The report makes no claim about the existence of a later Fermat prime.
