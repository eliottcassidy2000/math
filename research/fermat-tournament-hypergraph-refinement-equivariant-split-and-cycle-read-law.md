# Tournament and hypergraph refinement: a full symmetry obstruction, odd-group rescue, and exact read scaling

This is a mathematical analogue of [Euclid's Golden Geodesic cycle refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md), not a claim that the two graphs are the same. The paper's marked sphere/projective cycle register has a particular homology bit and grows by 10f²(k²−1). We use incidence-kernel states of an abstract r-uniform hypergraph, particularly the cyclic-triple hypergraph of a tournament with transitive vertex fibres.

## 1. The canonical tournament refinement

For a tournament T, replace each old vertex by k labeled copies and orient all inter-fibre arcs as the old arc. Choose a transitive order within each fibre. Then a directed triangle in the new tournament comes from exactly three distinct old vertices forming a directed triangle: all triangles with two vertices in one fibre are transitive, and so are the internal triples. Thus its cyclic-triple hypergraph is precisely the complete transversal lift of the old hypergraph. This is an actual tournament construction, not an arbitrary incidence matrix. More generally arbitrary internal tournaments add only the internal cyclic triples; below the transitive choice is essential.

For any r-uniform H with n active vertices and e distinct nonempty edges, replace each vertex by k copies and each old edge by all k^r transversal copies (call this H[k]). Work over F₂ initially. Write B for the vertex-edge incidence matrix and Z(H)=ker B, the even-cover state space. Define:
- L: replace an old edge by the sum of all its transversal lifts;
- P: send a fine edge to its old edge, extending linearly.

Let fibre summation on vertices be q. Then B P=q B_fine, hence P sends fine cycles to old cycles. Also B_fine L=k^(r−1) times the copy of B at every vertex, and P L=k^r id. Thus L embeds old cycles for every k; for odd k the canonical P is a retraction, and
```
Z(H[k]) = L Z(H) ⊕ ker P.
```
For even k, every L edge is itself a fine cycle, even when its old edge was not a cycle. This is a literal false-cycle warning: the lifted state must retain which combinations were legitimate before refinement.

**Exact dimension.** The image of B_fine contains the difference of any two copies of any active old vertex, by subtracting two lifts of the same incident edge. These span the n(k−1)-dimensional kernel of q. Modulo them the image is exactly im B, so rank(B_fine)=n(k−1)+rank(B). Therefore the number of fresh cycle directions is
```
dim Z(H[k])−dim Z(H) = e(k^r−1)−n(k−1).
```
For a tournament's complete edge graph, if internal edges are also retained, the cycle space dimension is binom(n−1,2) and refinement to nk vertices adds binom(nk−1,2)−binom(n−1,2). This is a different growth law from the geodesic dual graph. For the cyclic-triple model r=3: blow up C3 by two, giving six vertices, eight triangles, four new even-cover bits. Refining that six-vertex tournament by three adds 196 more bits; the cycle dimensions are 4 and 200. Odd-step reverse maps and lifts compose exactly across product factors, so fresh details form a direct-sum hierarchy.

## 2. Sharp no-go for all linear reverse maps, not just local ones

Let G=∏ S_k independently permute the copies inside the fibres. G fixes the coarse labelled register. If k is even and Z(H)≠0, there is **no G-equivariant linear retraction of L** on the fine cycle space, even an arbitrary nonlocal one.

For a nonzero old cycle z, choose one copied vertex in each fibre and copy all of z onto those choices. Each such word is a genuine fine cycle and they are in one G-orbit. For each E in the support of z sum these copied words over all k^r choices on E, fixing the other choices at defaults. Add these sums over E. The contribution to any old face F in the support is, for E=F, exactly all its fine copies once. If E≠F, each resulting lifted F is counted k^|E\F| times, hence cancels, since E,F are different and of equal arity. The sum therefore equals Lz. Any G-invariant linear R treats each copied z identically, and their total count is |supp z|k^r, even. Thus R Lz=0, contradiction. This generalizes the midpoint obstruction from local chains to *all* linear decoders in the uniform-hypergraph model.

**Prime-general version.** The same proof over F_p applies whenever p divides k (incidence signs can be fixed on old faces and copied). When p does not divide k, k^(−r)P is a canonical G-equivariant retraction. Over Z or a characteristic-zero DVR the denominator has an exact lower bound even on integral cycles: sum copied z over all k^n assignments. Each fine edge is repeated k^(n−r) times. Applying an invariant R gives
```
k^(n−r) R L z = k^n R(copy z),
R L z = k^r R(copy z).
```
Cancellation is legitimate in a torsion-free coarse lattice. For a primitive nonzero old cycle, a fully symmetric rational retraction therefore needs denominators divisible by the prime powers in k^r. Conversely P/k^r attains this with no extra primes. Exact local price is r·v_p(k). This is an explicit refinement-induced arithmetic charge; it is not the full shtuka transport entropy condition.

## 3. Why a genuine tournament symmetry escapes the binary obstruction

For an arbitrary finite symmetry subgroup A acting compatibly on the two registers, choose any linear retraction of L (finite-dimensional injection). If |A| is odd, the sum of its conjugates is again a retraction and A-equivariant, over F₂. Over F_p divide by |A| when p∤|A|. With the same named grouping, composition gives a coherent tower.

There is a strong intrinsic tournament distinction: every finite tournament automorphism group has odd order. Otherwise Cauchy's theorem supplies an involution, which swaps at least one pair of vertices and reverses their actual arc, impossible. Thus *the actual automorphism group of a refined tournament* preserving the partition never causes the binary averaging obstruction, even at even k. The full relabeling group on the marked flip coordinates, not an automorphism group of one oriented tournament, is the obstruction. This directly parallels the fivefold subgroup versus the full icosahedral symmetry in the spherical memory. Do not interchange an affine orientation action and a linear action on differences.

Even k also allows nonlocal **nonlinear** recovery of a full tournament from its cross-fibre constant subclass, equivariant under all relabelings preserving the fibre partition. On that subclass the coarse orientation is determined. Elsewhere select one representative per permutation orbit. Its stabilizer is an actual tournament automorphism group, hence has odd order; its induced action on the old vertices cannot swap the endpoints of any unordered pair within that pair's stabilizer. Orient one representative edge orbit arbitrarily, then transport it, obtaining an invariant coarse tournament, and extend equivariantly to the whole fine orbit. This set-theoretic construction does not preserve linear xor or cycle updates: the linear impossibility above stands. It shows why an unqualified demand for a 'symmetric inverse' is ambiguous.

## 4. Exact read price when independent detail refreshes

Use P on the fine state space; it is surjective for every k by copying a coarse cycle once. For odd k this is the canonical detail-refresh register above. For a linear coarse observable q∈F₂^e, its minimum coordinate read weight on Z(H) is
```
d(q) = min_a | q+B^T a |.
```
This follows because two linear functionals agree on ker B iff their difference is in the row space of B. The fine observable qP has *exact* read weight k^r d(q), for every k. The old observable is not magically private just because the register grows: this price pertains to the uniform fine-detail model, not the original geodesic experiment.

Proof: a fine representative is qP+B_fine^T y. With t_i of the k bits y in fibre i equal one, put s_i=k−2t_i. The total Hamming weight is
```
( e k^r − Σ_E (-1)^q(E) ∏_(i∈E) s_i )/2.
```
The polynomial to maximize is affine separately in each s_i∈{−k,−k+2,...,k}. It attains a maximum at a corner of the box, i.e. constant y within every fibre. Exactly the old row-space optimization remains, multiplied by k^r. In the complete edge graph with internal edges retained, the inside-fibre terms are extra nonnegative penalties that vanish at the same corners, so the formula still holds for r=2. For a cyclic-triple register with nontransitive internal banks, those additional terms need a separate analysis.

There is also no adaptive shortcut for an *exact linear observable on arbitrary allowed words*: on any path to a leaf, the queried coordinate functionals must span the target functional restricted to the state space (else a nonzero invisible difference changes the target). A fixed minimal bank attains the lower bound. Uniform kernel refresh has the same threshold for first access to a specific old bit when the old register is uniform over its cycle space. By contrast, minimum physical weight of a fine cycle with prescribed P output z is exactly |z|, not k^r|z|: at least one selected lift is needed per requested old edge and copying one representative per fibre attains it. The full canonical lift L has weight k^r|z|, but is not a shortest write. This is a concrete read/write separation analogous in spirit to the Golden Geodesic and Petersen examples, with different numbers.

## 5. Historical hypergraph crosswalk (wide archive scan, not a chronology of all math)

The keyword census found 56 distinct commits for 'hypergraph', with near-duplicates and some exploratory hypotheses; the following longer list merges independently useful sessions and related topology. Each entry is linked to an actual archive artifact/commit. Labels denote scope, not independent proof audits.

| Session / period | Retained hypergraph mechanism and what it gives this refinement |
|---|---|
| [Mar 8 S48](https://github.com/eliottcassidy2000/math/commit/d917f1ee3775eb9ab1f74876f2e992a13a10afb3) | 3-uniform hypergraph Burnside orbit count: count named triples under permutations rather than collapsing to the underlying pair graph. |
| [Mar 8 S48 general arity](https://github.com/eliottcassidy2000/math/commit/dc29df04e3e5993ca0493e041e1c65d89a67c530) | Orbit formula for uniform arities k; motivates retaining the r exponent of the blow-up. |
| [Mar 9 S50](https://github.com/eliottcassidy2000/math/commit/958fae2fd8742f01df719ae1af3121f034bdf0ad) | Connected hypergraphs by inverse Euler transform; distinct from the incidence-kernel dimension. |
| [Apr 3 S27](https://github.com/eliottcassidy2000/math/commit/ca38e476380f790c585c83a55550197cb7168705) | Tiling-level metagraph Q_m, separated from isomorphism nodes, with hypergraph enumeration exercise. Refinement uses the labeled carrier, quotient only after transporting it. |
| [Apr 17 THM-290](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) | Transitive sets = independence complex of cyclic-triple hypergraph. Use that elementary observation; the path-homology conjectures and general bipartite-star claims in this draft are not proved. |
| [May 29 S95](https://github.com/eliottcassidy2000/math/blob/0bef8c6c6ebeb96d57cea6cc6145baa3b8aa87ca/01-canon/theorems/THM-356-endpoint-transfer-witness-criterion.md) | Private child columns certify endpoint transfer rank; illustrates linear recovery by actual named witnesses instead of mere orbit count. |
| [Jun 3 S574](https://github.com/eliottcassidy2000/math/blob/70e7729f4082c794a282d2169e4a73c8bcee1c48/07-reflections/lrc-obligation-hypergraph-private-pivots-s574.md) | Clock obligations as hypergraph with private pivots; motivates separating named old constraints from new detail. |
| [Jun 28 S78](https://github.com/eliottcassidy2000/math/commit/3be806043bd1aa9ae7c0ab010f798ca88e16b6ad) | Weighted danger-cover nerve, inclusion-exclusion of intersection measures. Measure-zero witnesses require additional endpoint marks. |
| [Jul 1 S72](https://github.com/eliottcassidy2000/math/blob/25499c447d4414779c8a55daf07b85430b903eae/07-reflections/packing-is-easy-covering-is-hard.md) | Doubly regular QR cyclic-triple hypergraph design; spectral score shadows and packing/covering differ. New formula depends on e and incidence rank, not just regularity. |
| [Jul 16 S21](https://github.com/eliottcassidy2000/math/blob/f9870965f45cc8d1ba386331a331f6fc47e60446/05-knowledge/hypotheses/HYP-7027-even-cover-kikuchi-bridge-t1540-probe.md) | Proposed Moore-bound/Kikuchi slice bridge; even covers equal kernel states. This note was a research hypothesis, not completion of T1540. |
| [Jul 25 higher-order complex](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-2248-higher-interaction-defect-complex-and-tropical-trace-spectrum.md) | Arbitrary-arity minimal nonfaces in abstract word metrics; uniform r-arity blow-ups explicitly preserve their named whole-face support. |
| [Jul 25 THM-2305](https://github.com/eliottcassidy2000/math/blob/76e9c47616dd672f4428e1718d716ffa779cad0e/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md) | Canonical blocker/handoff hypergraph; keep joint words. The different basis choices in a recovery map can preserve the space while changing costs. |
| [Jul/Aug root-unitface THM-2339](https://github.com/eliottcassidy2000/math/blob/5558c0fe070869027e34932833228498889b1090/01-canon/theorems/THM-2339-prime-owner-deletion-and-target-allocation-hypergraph.md) | Composite-target prime-token allocations and Möbius colored hypergraph retaining owners; analogue of fixed old fibre labels. |
| [Aug 27 minimum response frontier](https://github.com/eliottcassidy2000/math/commit/b374f1e6bb85525fd077dd59488461d6ab429919) | Labelled failure sets, response quotients, optimal repair covers; exchange connectivity depends on the actual fibre. |
| [Sep 1 THM-4307](https://github.com/eliottcassidy2000/math/blob/f9d08f0980049bf06e1072c6ad3ccee5a5265197/01-canon/theorems/THM-4307-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md) | Safe deletions are a simplicial complex, minimal witness sets are nonfaces; repairs transversal problem. This prices deletion, not the new exact linear-read problem. |
| [Oct 21 Camion function audit](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc) | r-uniform p-adic interpolation at rate 1/r versus graph rate 1/2 in the archived model; independently motivates arithmetic arity charges, not a proof of the new denominator law. |
| [Oct 26 THM-4803](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) | Cyclic-triple structure fibre described through prime/linear modular tree, archive reports dualizing prime nodes/permuting linear children. Lexicographic refinement gives an explicit family preserving named modular fibres. |
| [Session87 validation audit](https://github.com/eliottcassidy2000/math/commit/f56c1d399d6b365ca5bba0e702a46406b49d5e1b) | Refuse truncated hypergraph compositions; fixed-width prototype still not generally certified. Retain as warning about enumeration cutoffs. |
| [Nov 13 S309](https://github.com/eliottcassidy2000/math/blob/0360192113ba3d05ef04d95b909136797177fad3/05-knowledge/results/session309_changing_module_returns_20261113/HYPERGRAPH_SEAMS.md) | A maximal disjoint cyclic-triple packing produces bounded exceptional set and transitive spine using H≥3^b; fits the transitive-fibre refinement exactly. |
| [Dec 11 elliptic moving palettes](https://github.com/eliottcassidy2000/math/commit/2d009221c70a07885111cc90bafa5a286292f05d) | Prime-labelled hypergraph alternatives at genuine torsion depths. Distinguish the prime-index charges of refinement from the prime hitting-set choices. |
| [Dec Witt abelian clocks](https://github.com/eliottcassidy2000/math/blob/d0a7d5aae72153757a0d68653dedc0ffc79aeaa1/research/witt-abelian-clock-precision-helly-arity-and-conflict-hypergraphs.md) | Pairwise compatibility insufficient in noncyclic split torsor; named conflicts require higher arities. |
| [Dec cubic named-jet cleanup](https://github.com/eliottcassidy2000/math/blob/d2d8d44d789eb361550164f1aa1dfae007119578/research/gilbreath-cubic-named-jet-cleanup-realizes-hypergraph-transversals.md) | Exact higher-degree cleanup hypergraphs via finitely assigned primes. Coordinates, not just cycle dimensions, must survive refinement. |
| [Dec 13 horned sphere interface](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/fermat_alexander_horned_sphere_tournament_interface_20261213.md) | Arbitrary Dowker interface and telescope maps; full suspension can lose nonabelian data. Our kernel refinement preserves linear data only. |
| [Dec 17 source-aligned saturation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/550f4379103980a08c08392c88f54a4c257cf6f1/sources/fermat-hypergraph-saturation-and-tensor-cut-rank-definition-test.md) | Every weighted hypergraph yields exact primitive-face Smith defects; cut symmetry forgets contained-face costs. The new refinement price r·v_p(k) gives an independent concrete arithmetic loss to compare with the local sum. |

## 6. Small exact replay

Rank and read weights were checked on graph triangle, four triples forming a Pasch even cover, and the literal cyclic-triple hypergraph of C3 blown up by two. All fibre sizes in the tests are explicit.

```js
const rank=cols=>{let B=new Map();for(let x of cols){while(x){let j=x.toString(2).length;if(B.has(j))x^=B.get(j);else{B.set(j,x);break;}}}return B.size;};
const test=(n,E,k)=>{let e=E.length,r=E[0].length,rows=E.map(a=>a.reduce((x,i)=>x|1n<<BigInt(i),0n)),F=[];for(let j=0;j<e;j++){let a=E[j];for(let z=0;z<k**r;z++){let t=z,x=0n;for(let i of a){x|=1n<<BigInt(i*k+t%k);t=Math.floor(t/k);}F.push({j,x});}}
 const rc=rank(rows),rf=rank(F.map(a=>a.x));if(rf!==n*(k-1)+rc)throw Error("rank");
 const min=(n,cols)=>{let best=cols.length;for(let s=0;s<1<<n;s++){let w=0;for(let c of cols){let v=Number(c.x)&s;v^=v>>>16;v^=v>>>8;v^=v>>>4;w+=((0x6996>>(v&15))&1)^(c.j===0?1:0);}if(w<best)best=w;}return best;};
 let mn=min(n,rows.map((x,j)=>({x,j}))),mf=min(n*k,F);if(mf!==k**r*mn)throw Error("read");
 return [n,e,k,r,e-rc,F.length-rf,mn,mf];
};
const cases=[];for(let k=1;k<=4;k++)cases.push(test(3,[[0,1],[1,2],[0,2]],k));
for(let k=1;k<=3;k++)cases.push(test(6,[[0,1,2],[0,3,4],[5,1,3],[5,2,4]],k));
const E=[];for(let a of [0,1])for(let b of [2,3])for(let c of [4,5])E.push([a,b,c]);
for(let k=1;k<=3;k++)cases.push(test(6,E,k));console.log(cases);
```

**Research boundary:** the even-cover model is a concrete combinatorial/arithmetic analogue. It proves a refinement symmetry law, not equivalence of a tournament to the Golden Geodesic, the actual spherical privacy threshold, or Levent's missing absolute shtuka definition. The next source-aligned task is to test generated real-rank filtrations and whether their prime-weighted transport inequality pays precisely this branching-index defect.
