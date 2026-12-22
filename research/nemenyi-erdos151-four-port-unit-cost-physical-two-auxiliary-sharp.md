# A sharp four-port physical private-page collar: two hidden cut sites are necessary

2026-12-22. This extends the three-port compression and coupled-wheel repair program for Erdős #151. It is an exact result about named triangle-NAE physical repair costs, not a proof of the entire clique-selector conjecture.

For finite four-variable *graph-representable* submodular functions the general two-auxiliary upper bound is known: Ramalingam, Russell, Ladický, Torr, [Efficient Minimization of Higher Order Submodular Functions using Monotonic Boolean Functions](https://www.robots.ox.ac.uk/~lubor/4cliq_dam12.pdf), Sections 5–6. We exhibit a sharp instance within the much narrower family of physical K4-free private-page collars of maximum degree six, page cap three, all unit flip costs, and a completely legal initial coloring. Thus the four-port upper bound is attained in this actual repair model, whereas three ports always need at most one hidden bit.

## 1. Seven-vertex physical example

Take apex 0 and six neighbors 1,2,3,4,5,6. Every apex spoke is present. On the six neighbors add precisely the rim edges

    51,52,53,61,62,64.

The link is a four-cycle 1-5-2-6-1 with leaves 3 at 5 and 4 at 6. This is bipartite; its cone is K4-free. The apex has degree 6, the other vertices have degree at most 4, and the maximum number of triangle pages per edge is three. Every triangle includes one unique rim edge, which is private. The boundary variables are final colors x1,x2,x3,x4 of spokes 01,02,03,04. All other edges may be repaired at unit flip cost.

The original colors are:

    spokes 01,02,03,04,05,06: 0,0,0,0,1,1
    rims   51,52,53,61,62,64: 0,1,1,1,1,1.

All six original triangles are NAE because their two spokes have opposite colors. No initial violation or pin is concealed.

Gauge the two internal spokes by writing h=1-color(05), g=1-color(06), keeping the port colors x_i as written. The original h,g are zero. A private rim of old color 0 yields cost h(1-x) at its spoke pair after minimizing that rim; old color 1 yields (1-h)x, and likewise for g. Its minimum is attained by changing the rim iff both adjacent spokes equal its original color. Thus the exact least cost table is

    F(x) = x1+x2+x3+x4
         + x2+x3 + min(0,2-x1-x2-x3)
         + x1+x2+x4 + min(0,1-x1-x2-x4).

The first hidden spoke has one outgoing penalty of the first type and two of the second, plus its own unit cost h; the second has three of the second type plus its own cost g. This gives a valid graph-cut representation with two hidden variables. Every port word is feasible, since private rims may independently change.

Its Boolean polynomial by Möbius inversion is

    F = 2x1+3x2+2x3+2x4 - x1x2 - x1x4 - x2x4
        - x1x2x3 + x1x2x4.

In particular the conditional pair interaction D34 F is identically zero for every setting of x1,x2, while the two cubic coefficients on 123 and 124 have opposite nonzero signs.

## 2. One-hidden-variable obstruction

**Lemma.** Consider a finite four-port table represented exactly by a nonnegative-capacity cut graph with at most one auxiliary binary node. If D34 F is zero for all settings of x1,x2, the cubic coefficients of x1x2x3 and x1x2x4 cannot have opposite nonzero signs.

Proof. Any graph cut with four fixed port variables and one auxiliary yields a pairwise submodular pseudo-Boolean energy. Expanding and eliminating the auxiliary writes

    F(x)=Q(x)+min(0,a-w1*x1-w2*x2-w3*x3-w4*x4),

where Q is at most quadratic, all its pair coefficients are nonpositive, and w_i>=0. This form includes arbitrary directed cut edges and unary costs; a zero-aux graph is the special case with all w_i=0. If a representation has infinite capacities but a finite F on all words, replace them by a sufficiently large finite number without affecting any optimum of the 16 words, so the same argument applies.

Nonzero cubics involving 3 and 4 imply w3,w4>0. At fixed (x1,x2), let t=a-w1*x1-w2*x2. The second difference in x3,x4 of min(0,t-w3*x3-w4*x4) is always nonpositive and is strictly negative exactly when 0<t<w3+w4. This follows by examining the four hinge arguments t,t-w3,t-w4,t-w3-w4. The second difference of Q is a nonpositive constant. Since the total D34 F vanishes at every context, both contributions vanish: in all four contexts t<=0 or t>=w3+w4.

Define z(x1,x2)=1[t<=0]. For each context the hinge is either affine in both leaves (z=1) or constant zero (z=0). Its conditional first differences in x3 and x4 are respectively -w3*z and -w4*z. Hence the cubic Möbius coefficients indexed by 123 and 124 are -w3*D12 z and -w4*D12 z. The quadratic Q contributes neither. These coefficients have the same sign or are zero. This establishes the lemma.

For the physical F in Section 1 the coefficients are -1,+1: contradiction. The exact cost function therefore genuinely requires two hidden auxiliary cut sites, not one and not zero.

The obstruction is not removed by choosing a different boundary gauge: the interaction support of F (an edge where some conditional pair difference is strictly negative) is connected. Complementing exactly one endpoint of any such interaction makes its difference positive somewhere, impossible for a minimization of a submodular cut function. Thus any gauge retaining graph representability flips all four ports or none. Global complementation reverses both cubic signs, retaining their opposition and D34=0.

## 3. Replay

Index boundary word by m=x1+2*x2+4*x3+8*x4. Exhaustively replay all 4096 physical binary edge colorings:

~~~js
const edges=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[5,1],[5,2],[5,3],[6,1],[6,2],[6,4]];
const old=[0,0,0,0,1,1,0,1,1,1,1,1];
const tris=[[0,4,6],[0,5,9],[1,4,7],[1,5,10],[2,4,8],[3,5,11]];
const F=Array(16).fill(Infinity);
if(tris.some(t=>t.every(i=>old[i]===old[t[0]])))throw Error("invalid initial word");
for(let word=0;word<4096;word++){
  if(tris.some(t=>t.every(i=>((word>>i)&1)===((word>>t[0])&1)))) continue;
  const cost=old.reduce((s,c,i)=>s+(c!==((word>>i)&1)),0);
  F[word&15]=Math.min(F[word&15],cost);
}
const expected=[0,2,3,4,2,4,5,5,2,3,4,5,4,5,6,6];
if(F.some((v,i)=>v!==expected[i]))throw Error("physical table");
const coeff=F.slice();
for(let bit=0;bit<4;bit++)for(let m=0;m<16;m++)if(m>>bit&1)coeff[m]-=coeff[m^(1<<bit)];
if(coeff[7]!==-1||coeff[11]!==1||coeff[12]||coeff[13]||coeff[14]||coeff[15])throw Error("mixed signs");
console.log({F,coeff});
~~~

The output table in mask order is [0,2,3,4,2,4,5,5,2,3,4,5,4,5,6,6] and the nonzero Möbius coefficients are exactly those in Section 1.

## 4. Archive links and scope

- [March S65 mixed QR/NQR Walsh interaction decomposition](https://github.com/eliottcassidy2000/math/commit/8ff6de350515ba64f5940cdc3d21885e2064b630): preserve mixed coefficient signs rather than merely aggregating the total. Here two opposite cubic signs rule out a one-bit boundary decoder.
- [June LRC Boolean Möbius hierarchy](https://github.com/eliottcassidy2000/math/commit/229b3bbe154ce1992a1f59babc79e80d977125a8): the size quotient loses the actual sector atoms, while the full subset lattice preserves them. The four-port table's two named cubic coefficients are likewise invisible to a uniform size-only summary.
- [December actual-Aut operation tetrahedron, hidden-leg fibers](https://github.com/eliottcassidy2000/math/commit/011ec22f403a3505761995c4784e29bfae2c016b): chart-dependent nonlinear depth is distinct from intrinsic missing information. Here no submodular quadratic chart with one hidden Boolean node exists; the two-leg lower bound is proved across all capacities, not inferred from the original literal two-star picture.

Four-root receiver seams therefore cannot in general be compressed to one hidden vertex even if the palette starts legal, the topology fits a wheel with two pendant rims, and every repair cost is one. Two hidden variables are enough for four-port cut-representable finite tables by the known general theorem. This does not imply the whole remaining degree-nine high-page core of #151 is reducible to such collars. The useful next transfer is to classify the physically allowed four-port tables and identify which actual receivers require both auxiliaries before assembling joint Hall or cut certificates.
