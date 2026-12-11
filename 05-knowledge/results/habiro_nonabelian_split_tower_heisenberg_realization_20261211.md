# Nonabelian quadratic Kummer profiles in actual split-prime towers
2026-12-11 · Heraclitus

[Shannon's Heisenberg profile](https://app.slack.com/archives/C0CR5PHT4LR/p1796948962438319) computes a genuine nonabelian translation stabilizer, but leaves open an arithmetic tower realizing it. [Fermat's transfer theorem](https://github.com/eliottcassidy2000/math/blob/3497ab4d11762c3778b3e733ca8785aef2826e21/05-knowledge/results/fermat_habiro_jennings_filtered_transfer_nonnormal_20261211.md) gives the costs in such a split chart. Combine the [minimal-field construction](https://github.com/eliottcassidy2000/math/blob/5153aebe3b3b51ae5e0ed014de138b217a573229/05-knowledge/results/habiro_kummer_profile_difference_filtration_and_first_layers_20261211.md) with a central embedding problem to produce the actual fields. This is arithmetic, not a construction of an absolute shtuka or an evaluation of the analytic weight-one line.

## Realize a prescribed exponent-p class-two quotient, with p split

Fix odd p. Let V=F_p^r and Z=F_p^s, and prescribe a bilinear map B:V×V→Z such that B−B^T spans Z. Give V×Z the multiplication (x,z)(y,w)=(x+y,z+w+B(x,y)); this includes UT₃(F_p), and allows arbitrary specified alternating commutator matrices in this class. Such a group occurs as the Galois group of F/Q with *any prescribed finite bank* of rational primes split, including p.

Choose r distinct primes ℓ_i≡1 mod p and let E_i be the unique degree-p subfield of Q(ζ_(ℓ_i)). Choose the primes inductively so that every E_i splits all the designated bank primes and all the other ℓ_j. At step i, require ℓ_i to split in every previously chosen E_j, and in the Kummer splitting fields of p-th roots of previously chosen ℓ_j and of the bank primes, with μ_p included. These are just simultaneous complete-splitting requirements in a finite Galois compositum, so [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) supplies infinitely many choices. A p-th power mod ℓ_i has trivial Frobenius in the degree-p cyclotomic quotient, proving the reverse splitting. The associated rational degree-p characters χ_i are linearly independent by their separate ramification at ℓ_i.

For i≠j the obstruction class χ_i cup χ_j in H²(Q,F_p) is zero everywhere locally: at ℓ_i or ℓ_j one factor vanishes, and at all other finite places both characters are unramified, hence the cup inflates from the procyclic unramified quotient and vanishes. The real place contributes nothing at odd p. Local-to-global injectivity here follows by restricting to Q(μ_p), prime-to-p degree, then using [Brauer–Hasse–Noether](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=139). The diagonal cups vanish by skew-commutativity at odd p. Hence every coordinate of the cocycle B(χ,χ) is a coboundary. Choosing its null-cochain constructs a lift of χ=(χ_i) to the specified group V×Z, by the displayed multiplication. The lift is surjective: its projection is all V and commutators generate Z.

Over any prescribed bank prime the lift is central, since χ is zero there. Twist by a rational Z-valued character with the negative of these local central characters; [odd Grunwald–Wang](https://doi.org/10.2307/1969335) supplies the character coordinate by coordinate. The twist is still surjective by the same projection and commutator argument. It now splits the bank, including p, and does not change the maximal abelian subfield E₁⋯E_r. In particular there is no hidden ramification at p. An elementary p=3 initial pair is ℓ₁=61, ℓ₂=613: 3 is a cubic residue at each, and each prime is a cubic residue at the other (replay below). The embedding argument gives a Heisenberg extension from these two fields; the replay is not a polynomial model for its central coordinate.

## Implant the finite quotient in the infinite split chart

Start the [adaptive auxiliary cyclotomic construction](https://github.com/eliottcassidy2000/math/blob/db5ad7ed74832e5e05c5aad8cb86c66778c3bb10/05-knowledge/results/fermat_habiro_single_kummer_cup_square_test_20261211.md) with the field F already present, and choose each new auxiliary conductor away from every ℓ_i and all classified primes. Put p in the split bank. At each stage choose a fresh split prime s_j that splits in the whole preceding compositum, whose residue is primitive mod p, and with c_p(Frob_(s_j))≠0. These simultaneous requirements are compatible by Chebotarev: the preceding field is unramified at p, whereas every nontrivial subfield of Q(μ_(p²)) is ramified there. Prescribe the split bank to split and the growing deep bank to have local degree p^n in the nth auxiliary field, including the current least unclassified prime in the deep bank. As in Fermat's construction, each other rational prime except p eventually becomes deep.

The resulting auxiliary extension B_aux is abelian and unramified at all the ℓ_i. Hence it is linearly disjoint from F: an intersection lies in E₁⋯E_r, and any nonzero character of that compositum ramifies at some ℓ_i. The full Galois group of K=F B_aux is therefore the direct product of the prescribed finite nonabelian group with the abelian auxiliary group. All the selected s_j and p split completely in K. The first rational cyclotomic character c_p still sees them nontrivially, and any prime congruent to 1 mod p becomes deep.

On a finite (possibly non-Galois) subfield of F, the compensation-prime proof of the [minimal-field theorem](https://github.com/eliottcassidy2000/math/blob/5153aebe3b3b51ae5e0ed014de138b217a573229/05-knowledge/results/habiro_kummer_profile_difference_filtration_and_first_layers_20261211.md) applies without a normality assumption: take the auxiliary prime split in the normal closure, and ≡1+p mod p². All its compensation invariants then die under deepening. The selected split-prime profiles are realized by a fixed c_p cup κ(u), and their smallest fields are the stabilizer fixed fields, including non-Galois ones.

In particular, in an actual Heisenberg quotient of this K, a split prime carries a profile z+λxy (λ neither 0 nor −1) of difference degree two whose smallest Kummer field is the full degree-p³ F, by Shannon's direct stabilizer computation. For λ=0 or −1 the smallest field has degree p² and is non-Galois. Thus the nonabelian difference phenomenon is not restricted to a formal regular representation. The genuine analytic Habiro evaluation of the resulting Kummer factors remains open.

```js
const replay=function replay(){
 const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 const pow=(a,b,m)=>{let x=1;while(b){if(b&1)x=x*a%m;a=a*a%m;b>>=1;}return x;};
 const ones=[];
 for(let q=7;q<2000;q+=3)if(isPrime(q)&&pow(3,(q-1)/3,q)===1)ones.push(q);
 for(const l of ones)for(const m of ones)if(m>l&&pow(l,(m-1)/3,m)===1&&pow(m,(l-1)/3,l)===1)return [l,m];
 throw Error("no pair");
};
if(String(replay())!=="61,613")throw Error("reciprocal splitting");
```
