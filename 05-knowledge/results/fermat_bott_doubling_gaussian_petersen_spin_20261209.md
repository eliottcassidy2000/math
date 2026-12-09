# Fermat doubling is a Bott clock, but its integral coordinates matter

**PROVED:** an equivariant real Clifford realization of the complete Fermat doubling clock; an exact obstruction to a signed-permutation version in its marked integral frame; recovery of a Fermat factor from a second primitive triangle by one Gaussian comparison; and a quaternionic description of the five three-edge Petersen fibres. **OPEN:** existence of a sixth Fermat prime. These identify what a successful triangle argument would have to produce; they do not produce a second triangle for every later index.

**Inheritance.** Use the [Fermat circle and digit-growth obstruction](fermat_circle_cap_20261203/README.md), [Gauss/Farey factor recovery](fermat_factor_seven_depth_farey_20261209/README.md), [the 3,5,15 Moore filter and four constructible bridges](fermat_pythagorean_moore_packets_20261204/README.md), [rooted Moore geometry](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), [the marked 15-edge Petersen atlas](petersen_3_5_15_flat_and_spc_20261208/README.md), and the [arithmetic tetrahedron](f_g_tournament_platonic_three_to_five_20261208.md). The lattice/real distinction is the same test requested in the [same-frame height comparison](same_frame_integral_lift_height_dichotomy_20261209.md). External baselines: [Atiyah–Bott–Shapiro, Clifford modules](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf), [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf), [Fermat Search](https://www.fermatsearch.org/), and [Conrad on Fermat factors](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf). Only \(F_0,\ldots,F_4\) are known prime, and \(F_5\) is composite; that does not settle all subsequent indices.

## 1. The real Bott block is the actual doubling clock

For \(n\ge2\) set \(L=2^n\), \(r=2L\), \(N=F_n=2^L+1\), and \(H=\mathbb R^{\{1,\ldots,N-1\}}\) with its marked orthonormal residue basis. Let \(D\) be multiplication by 2 modulo \(N\), acting by permutation. **There are \(r\) anticommuting orthogonal complex structures \(J_0,\ldots,J_{r-1}\) on \(H\) for which \(D J_j D^{-1}=J_{j+1}\)** (indices modulo \(r\)). This is true whether or not \(N\) is prime.

First, for every prime \(p\mid N\), \(2^L=-1\bmod p\) and \(\operatorname{ord}_p(2)=2L\). For any nonzero residue \(x\bmod N\), the exact return of \(x\) under doubling has the same length: a return would give an identity for 2 modulo \(N/\gcd(x,N)>1\), and hence at some such \(p\). Thus \(D\) consists of full \(r\)-cycles everywhere off zero, including on nonunits.

For the Bott construction use \(\mathrm{Cl}_{0,r}\) (each standard generator squares to \(-1\)). Here \(8\mid r\), so periodicity gives
\(\mathrm{Cl}_{0,r}\simeq M_{2^{r/2}}(\mathbb R)=M_{2^L}(\mathbb R)\). Its irreducible real module has exactly dimension \(N-1\). In the generator space let \(g=(0\,1\,\cdots\,r-1)\) be the cyclic permutation. The orthogonal decomposition of \(g\) has one fixed line, one \(-1\) line, and oriented rotation planes of angles \(2\pi j/r\), \(1\le j<L\). Lift it to a Pin element \(W\) as the unit vector on the \(-1\) line times the commuting spin lifts of those rotations. Choose the orthonormal generators to act skew-orthogonally, e.g. average a metric over their finite signed-monomial group. Unit vectors then act orthogonally. The reflection vector commutes with all these even plane factors.

Raising to \(r\) yields \(W^r=(-1)^{L+\sum_{j=1}^{L-1}j}=1\), since \(4\mid L\); the order is \(r\) because the Pin projection has order \(r\). In its irreducible module the trace of a Clifford element is the scalar coefficient times \(2^L\): every nonidentity basis monomial anticommutes with some generator, hence has trace zero. For odd \(k\), \(W^k\) is odd and has zero scalar coefficient. For nonzero even \(k\bmod r\), the scalar coefficient is a sign times
\(\prod_{j=1}^{L-1}\cos(\pi j k/r)\). If \(k=2^a u\) with \(u\) odd, then \(j=r/2^{a+1}\) is in this range and its factor vanishes. This proves equality of the cyclic real characters of \(W\) and \(D\): trace \(2^L\) at the identity and zero elsewhere. The orthogonal representations are therefore isometric (an intertwiner can be made orthogonal by its polar decomposition). Ordinary conjugation by this odd Pin lift takes \(e_j\) to \(-e_{j+1}\); using \(J_j=(-1)^j e_j\) removes the alternating sign. This proves the equivariant assertion, not just an equality of counts.

**What distinguishes the prime.** On the subspace spanned by *unit* residues the same fully cyclic \(\mathrm{Cl}_{0,r}\) structure exists iff \(N\) is prime: its positive dimension is \(\varphi(N)\le 2^L\), and a nonzero \(\mathrm{Cl}_{0,r}\)-module must have dimension a multiple of \(2^L\). Likewise every nonempty proper union of gcd shells has insufficient dimension to be invariant under all \(J_j\). The full nonzero permutation alone is therefore exactly the wrong scope for excluding composites; the arithmetically marked unit subspace is a complete test. No construction of its requisite deficit for all \(n\ge5\) is asserted.

## 2. The integral restriction is not an arbitrary choice of coordinates

In the original orthonormal residue basis, **no** such cyclic system can consist of integral orthogonal matrices. In fact the obstruction applies to any \(r\)-cycle on the list of generators implemented by a signed-permutation operator on a minimal integral orthonormal module, even if some generator signs are reversed.

An integral orthogonal matrix is a signed permutation. Forget the signs of the \(J_j\): their underlying permutations are commuting involutions. They give an action of \(E=\mathbb F_2^r\) on the \(2^L\) coordinate labels. It is transitive, since each orbit would otherwise span a smaller positive Clifford module. Its kernel \(C\) has dimension \(L\) (a transitive abelian action has equal stabilizer and kernel). For \(x\in C\), the product of the indicated \(w=|x|\) signed generators is diagonal with square \(+I\). Anticommutation and \(J_j^2=-I\) give its square as \((-1)^{w(w+1)/2}I\), so \(C\) must be singular for this quadratic function.

Cyclic transport makes \(C\) shift-invariant. Under \(E=\mathbb F_2[t]/((t+1)^r)\), this is an ideal because \(r\) is a power of two. The unique dimension-\(L\) ideal is generated by \((1+t)^L=1+t^L\). But that generator has weight two, hence square sign \(-1\), a contradiction. This applies also to known Fermat primes \(F_2,F_3,F_4\). It rules out a very concrete same-orthonormal-frame approach without touching the real construction, and points to a nonorthogonal lattice or a different generator transport if one wants an integral refinement. It makes no assertion that all integral lattices fail.

## 3. The triangle test supplies the complementary arithmetic mark

Put \(A=2^{L/2}\). The inherited Gaussian count says that \(N=A^2+1\) has a second primitive circle point iff it is composite; it is never a proper prime power. Here is a short **extraction** that can be applied directly to any verified alternative \((a,b)\), using either ordered signed chart. For \(\beta=a+ib\),
\[
 U+iV=(A-i)\beta,\qquad
 U=Aa+b,\quad V=Ab-a .
\]
Then \(U^2+V^2=N^2\). If \(\beta=z\bar w\) and \(A+i=zw\) after an overall Gaussian unit, the displayed product is \(N(z)\bar w^2\) up to that unit. The two Cartesian coordinates of the square of a primitive odd-norm Gaussian integer are coprime. Indeed an odd split prime dividing both would force both its Gaussian primes to divide \(w\); an inert prime gives the same implication, and 2 is excluded by odd norm. Therefore
\[
                         \gcd(N,U,V)=N(z)
\]
is the proper integer factor for a genuinely different point (overall conjugation exchanges the complementary allocations). This joins the two geometric comparisons into a factor *readout*, not a search over candidate factors. For \(F_5\), the pair \((62264,20449)\) gives \(6700417\), and the complementary factor is 641. The same coordinates also supply the primitive triangle \((2546473072,3458644095,F_5)\).

There is a useful exact depth filter on any alternative witness. Write its odd Euclidean coordinate as \(a\), its even one as \(b\), and \(s=v_2(b)\). Then \(b<A\) and
\[
 v_2(a^2-1)=2s,\qquad
 a\equiv\pm1\pmod{2^{2s-1}},\qquad 2\le s\le L/4 .
\]
The lower bound is reduction modulo 8. The valuation follows from \(a^2-1=2^L-b^2\); \(2s<L\) since \(b<A\). The two factors \(a-1,a+1\) have valuations one and \(2s-1\). If \(s>L/4\), a nontrivial positive \(a\) in either branch is at least \(2A-1\), impossible on the circle. Thus the ordinary Fermat point has a very deep even coordinate, while every alternative stays in a lower dyadic window. This complements the inherited **factor-depth** condition, which applies to \(p-1\), not to \(b\).

The prime can play two separate triangle roles. For an odd prime \(p\) on the odd leg, the only primitive triangle is \((p,(p^2-1)/2,(p^2+1)/2)\); for a Fermat candidate that partner hypotenuse is already divisible by 5 for \(n\ge2\), since \(F_n\equiv2\bmod5\). This closes a particular simultaneous-prime route, not the status of \(F_n\). As a hypotenuse, a prime \(F_n\) has its canonical \((F_n-2,2A,F_n)\). The inherited classification of four **fully constructible** triples closes by the known failure of \(F_5\), even if a later Fermat prime exists. It imposes exactly the extra geometric hypothesis that this prime conjecture does not supply.

## 4. A literal three-by-five spin atlas on Petersen

Use the standard Euclidean 4-plane of coordinate sum zero in \(\mathbb R^5\). The 15 Petersen edges are disjoint duad pairings \(ab\mid cd\), omitting one of five labels. Negating the two perpendicular unit differences \(u=(e_a-e_b)/\sqrt2,\ v=(e_c-e_d)/\sqrt2\) is precisely the double transposition \((ab)(cd)\). In the spin group its lift is \(\pm uv\), with square \(-1\). For a fixed omitted label, restrict to the marked 3-plane where that coordinate is zero. The three axes fixed by the three double transpositions there are the mutually perpendicular normalized sign patterns \(++--,+-+-,+--+\) on the four other coordinates. The three lifted half-turns are therefore the three quaternion units, up to sign. In particular they pairwise anticommute. Conversely anticommuting lifts have commuting images; the centralizer in \(A_5\) of each double transposition is precisely its Klein four subgroup, so different omitted-label fibres never anticommute. This is a spin measurement that recovers the five triples among the fifteen edges without numbering their rows artificially.

A regular \(\{p,q\}\) plane tiling satisfies \(1/p+1/q=1/2\) and gives the three marked types \((3,6),(4,4),(6,3)\). For convex regular polyhedra strict inequality gives the five \((3,3),(3,4),(4,3),(3,5),(5,3)\). In the \((2,p,q)\) reflection chart, the corresponding unit-normal Gram determinant is \(1-\cos^2(\pi/p)-\cos^2(\pi/q)\); the Clifford top product has square equal to the determinant on the Euclidean realizable cases, by orthogonalization. Thus the plane rank collapse and the spherical three-dimensional frame are exact typed geometric statements. Separately, the rooted degree-two Moore neighborhoods are triangles, the cubic Petersen root has a tetrahedral chart, and the Moore trace divisibility produces \(3,5,15\) as admissible spectral values before existence is tested. Berggren's three successors have a **parent plus three children**, not three forwards at an already entered cubic Moore vertex. These three uses of “3” have maps here but do not create a Fermat cutoff.

**Next test.** The arithmetic target is still a uniform source of a second positive circle point, or equivalently a proper Gaussian split, with the dyadic depth and coprimality checked in one frame. The real lift shows why phase and Bott rank alone are insufficient; the standard orthonormal integral lift cannot enforce the missing arithmetic condition. A useful next experiment is a nonorthogonal Gaussian lattice with marked unit projection and primitive determinant constraints, not a higher-dimensional repetition of the unmarked clock.

## Replay

The replay checks the first \(r=8\) Pin lift numerically in the Clifford monomial basis, the five commuting blocks exactly, and the factor extraction exactly.
~~~js
const assert=(b,m)=>{if(!b)throw Error(m);};
const R=n=>Array.from({length:n},(_,i)=>i);
const wt=x=>x.toString(2).replaceAll("0","").length;
const r=8,Z=()=>new Float64Array(1<<r);
const one=Z();one[0]=1;
function signed(a,b){
 let k=0;for(let i=0;i<r;i++)if(a>>i&1)k+=wt(b&((1<<(i+1))-1));
 return k%2?-1:1;
}
function prod(a,b){
 const z=Z();
 for(let i=0;i<a.length;i++)if(a[i])
  for(let j=0;j<b.length;j++)if(b[j])z[i^j]+=signed(i,j)*a[i]*b[j];
 return z;
}
const near=(a,b)=>a.every((v,j)=>Math.abs(v-b[j])<1e-10);
let W=one;
for(let i=0;i<r-1;i++){
 const a=Z();a[1<<i]=Math.SQRT1_2;a[1<<(i+1)]=-Math.SQRT1_2;W=prod(W,a);
}
const P=[one];for(let i=1;i<=r;i++)P.push(prod(P[i-1],W));
assert(near(P[r],one)&&P.slice(1,r).every(x=>Math.abs(x[0])<1e-10),"Pin period and trace");
for(let i=0;i<r;i++){
 const a=Z(),b=Z();a[1<<i]=1;b[1<<((i+1)%r)]=-1;
 assert(near(prod(prod(W,a),P[r-1]),b),"twisted adjoint");
}
const E=[];
for(let x=0;x<5;x++){
 const [a,b,c,d]=R(5).filter(i=>i!==x);
 E.push([a,b,c,d],[a,c,b,d],[a,d,b,c]);
}
const T=E.map(([a,b,c,d])=>R(5).map(i=>i===a?b:i===b?a:i===c?d:i===d?c:i));
for(let j=0;j<15;j++)for(let k=0;k<15;k++){
 const commute=R(5).every(a=>T[j][T[k][a]]===T[k][T[j][a]]);
 assert(commute===(Math.floor(j/3)===Math.floor(k/3)),"five Klein blocks");
}
const N=4294967297n,U=65536n,a=62264n,b=20449n;
const gcd=(u,v)=>v===0n?(u<0n?-u:u):gcd(v,u%v);
assert(a*a+b*b===N&&gcd(N,gcd(U*a+b,U*b-a))===6700417n,"Gaussian split witness");
console.log("Pin 8-cycle, Petersen commuting blocks, and the Gaussian split checked");
~~~
