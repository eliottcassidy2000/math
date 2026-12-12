# Inner stabilizers of silent Heisenberg Cayley selectors

December 12, 2026. The [Heisenberg selector formula](https://github.com/eliottcassidy2000/math/commit/23197046167938e96fc3782cc875a4c32b288abf) counts connection sets on a fixed group. Here we count them modulo **inner conjugation**, and identify which inner subspaces can fix how many selectors. Inner-conjugacy orbits are not necessarily whole group-automorphism orbits or tournament isomorphism classes. This refines the signed, mod-2 silent-pair invariant, not a full adjacency-spectrum classification.

## Fixed selectors, including over extension fields

Let \(q=p^e\) for an odd prime \(p\) and \(f=\operatorname{ord}_p(2)\) odd. Write \(Q=2^f\) and \(G=H_{q,m}\) for the Heisenberg group with center \(\mathbb F_q\) and symplectic quotient \(V=\mathbb F_q^{2m}\). Put \(d=q^m\), \(a=(q^{2m}-1)/(2f)\), \(b=(q-1)/(2f)\), and
\[
 I_j(Q)=\sum_{r=0}^j {j\brack r}_Q\,Q^{r(j-r)}
\]
for the number of idempotents in \(M_j(\mathbb F_Q)\). A silent selector is a connection set choosing one of \(g,g^{-1}\) for every \(g\ne1\), whose group-algebra indicator is idempotent over \(\mathbb F_2\).

For an \(\mathbb F_p\)-subspace \(U\subseteq V\), let \(k=\dim_{\mathbb F_p}U\). For each nonzero central label \(\ell\in\mathbb F_q\), put
\[
 \omega_\ell=\operatorname{Tr}_{q/p}(\ell\omega),\qquad
 2t_\ell=\operatorname{rank}(\omega_\ell|_U),\qquad r_\ell=k-2t_\ell .
\]
Choose one \(\ell\) from each orbit under multiplication by \(2\) and \(-1\). The number fixed by every inner conjugation in \(U\) is
\[
 \boxed{F(U)=2^a\prod_{[\ell]} I_{p^{em-t_\ell-r_\ell}}(Q)^{\,p^{r_\ell}}.}
\]
For \(\mathbb F_q\)-linear \(U\), all the factors have the same \(t_\ell,r_\ell\). For general \(U\) one must retain the central label; dimension alone loses information.

### Matrix-factor proof

Use the finite Heisenberg [Schrödinger model](https://arxiv.org/abs/0705.4556) in the following algebraic form. Fix a primitive \(p\)-th root \(\zeta\in\mathbb F_Q\). The nonzero center character \(z\mapsto\zeta^{\operatorname{Tr}(\ell z)}\) acts on \(\mathbb F_Q\)-valued functions of one \(\mathbb F_q^m\) coordinate, of dimension \(d\), by translations and character multipliers. The multipliers Fourier-project to any coordinate, and the translations then produce every matrix unit. The central Fourier projections separate the \(q-1\) factors; the trivial center factor splits into \(q^{2m}\) scalar characters by the abelian Fourier transform. Their squared dimensions sum to \(|G|\), giving the full split algebra. Binary Frobenius multiplies each label by \(2\); its nontrivial orbits have length \(f\). Each orbit descends to one matrix or scalar factor over \(\mathbb F_Q\), by evaluating a Frobenius-fixed tuple at its representative. Inversion exchanges each factor with the factor indexed by the negative orbit, since \(f\) is odd.

Write \(*\) for inversion. A selector satisfies \(E+E^*=1+\sum_{g\in G}g\). On nontrivial factors it chooses an idempotent in one member of each inverse pair, and the other is its anti-image complement. The trivial component is fixed by augmentation \((|G|-1)/2\bmod2\), which ensures the identity coefficient is zero. The \(a\) nontrivial scalar pairs therefore contribute \(2^a\) independently of \(U\).

On a matrix component invariance under inner \(U\) means commuting with the translation/multiplier operators for \(U\). Their commutation factors are governed by \(\omega_\ell\), a nondegenerate symplectic form on the underlying \(\mathbb F_p\)-space of dimension \(2em\). In symmetric Heisenberg coordinates the actual multiplication of the chosen operators has the cocycle \(\zeta^{\omega_\ell/2}\), so a symplectic change of \(\mathbb F_p\) basis preserves the twisted matrix algebra even if it is not an \(\mathbb F_q\)-linear change of the original group. Put \(U\) in symplectic normal form: \(t_\ell\) full Weyl pairs and \(r_\ell\) independent commuting coordinate generators. The full pairs generate a matrix tensor factor of dimension \(p^{t_\ell}\). The commuting generators split the remaining space into \(p^{r_\ell}\) joint eigenspaces, each giving a multiplicity space of dimension \(p^{em-t_\ell-r_\ell}\). Thus the commutant is the product of \(p^{r_\ell}\) full matrix algebras of that degree. Counting idempotents in each by its image and complementary kernel gives precisely the displayed formula. The inverse component is invariant automatically because inversion preserves conjugation.

## Orbits and the order-343 census

All nonzero elements of the inner action group \(V\) generate an \(\mathbb F_p\)-line \(L\). On a line \(t_\ell=0,\ r_\ell=1\) in every factor. By Burnside the exact inner orbit count is
\[
 \frac{F(0)+(q^{2m}-1)F(L)}{q^{2m}},
 \qquad F(L)=2^a I_{p^{em-1}}(Q)^{pb}.
\]
If exact stabilizers are wanted, subspace-lattice inversion gives
\(\#\{\operatorname{Stab}=U\}=\sum_{W\supseteq U}(-1)^h p^{\binom h2}F(W)\), with \(h=\dim W-\dim U\).

For \(q=7,m=1\), the [order-343 count](https://app.slack.com/archives/C0CR5PHT4LR/p1797016779.340669) is \(F(0)=2{,}813{,}201{,}081{,}520{,}835{,}442{,}770{,}432\). Any of the eight inner lines fixes 32,768 selectors. The whole inner group fixes 512, and being fixed by two distinct lines implies being fixed by the whole group. Thus:
 
| exact inner stabilizer | labeled selectors | inner orbits |
|---|---:|---:|
| all of \(V\) | 512 | 512 |
| one line | 258,048 | 36,864 |
| trivial | 2,813,201,081,520,835,442,511,872 | 57,412,266,969,812,968,214,528 |
| total | 2,813,201,081,520,835,442,770,432 | **57,412,266,969,812,968,251,904** |

For \(q=7\), \(m\to\infty\), the [selector entropy](https://github.com/eliottcassidy2000/math/commit/47b88ae5506d1b1633254393abf5aa894cb87a65) is \(5/21\) bits per vertex. The entropy conditioned on invariance under one line is \(8/147\) bits per vertex: \(\log_2 I_j(8)=3j^2/2+O(\log j)\) from the Gaussian coefficient product, and the line replaces the size-\(7^m\) factor by seven size-\(7^{m-1}\) factors. A fixed line is a lower bound on the set with nontrivial stabilizer, and the union of all lines is an upper bound with only a subexponential factor. Hence a uniform selector has nontrivial inner stabilizer with probability
\[
 2^{-(9/49+o(1))\,7^{2m+1}}.
\]

## A two-dimensional extension-field control

For \(q=49,m=1\), take two \(\mathbb F_7\)-planes in \(V\). The \(\mathbb F_{49}\)-line \(U_1=\{(x,0)\}\) is isotropic in every label, and fixes \(2^{400+392}\) selectors. For \(U_2=\mathbb F_7(1,0)+\mathbb F_7(0,1)\), the restricted form has rank zero exactly when \(\operatorname{Tr}(\ell)=0\). The six nonzero trace-zero labels give one inverse-Frobenius pair, and the 42 other labels give seven pairs with rank two. Thus \(U_2\) fixes \(2^{400+49}I_7(8)^7\) selectors. Both inner groups have order 49, but their fixed counts are different. The distinction is the vector of ranks across labels, not one aggregate subgroup dimension.

## Archive draws

* [Primitive phase Euler series](https://github.com/eliottcassidy2000/math/commit/b20501f4bff1be2bf0e612c0dfaf415bce7e0d7f): invert fixed counts to isolate exact stabilizers.
* [Mixed Lagrangian profiles](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0): decompose a restricted alternating form into radical and full pairs, not just dimension.
* [Voltage-incidence translation stabilizers](https://github.com/eliottcassidy2000/math/commit/a7d793e773724f19484f59301f276e71ddd119b0): count under a specified internal stabilizer action without conflating its orbits with ambient graph isomorphism.

## Node.js arithmetic replay

```javascript
function gaussian(n,r,q){
 if(r<0||r>n)return 0n;
 let a=1n,b=1n;
 for(let i=0;i<r;i++){a*=q**BigInt(n-i)-1n;b*=q**BigInt(r-i)-1n;}
 if(a%b)throw Error("Gaussian coefficient");
 return a/b;
}
function I(d,q){
 let n=0n;for(let r=0;r<=d;r++)n+=gaussian(d,r,q)*q**BigInt(r*(d-r));
 return n;
}
const F0=2n**8n*I(7,8n), FL=2n**8n*I(1,8n)**7n, FV=512n;
const z=F0-8n*(FL-FV)-FV, orb=(F0+48n*FL)/49n;
if(z%49n || (FL-FV)%7n || orb!==z/49n+8n*(FL-FV)/7n+FV)
 throw Error("stabilizer strata");
if(F0!==2813201081520835442770432n||orb!==57412266969812968251904n)
 throw Error("343 totals");
const seen=new Set();let rank=[0,0];
for(let a=0;a<7;a++)for(let b=0;b<7;b++){
 if(a===0&&b===0)continue;
 const key=(x,y)=>x+7*y;
 if(seen.has(key(a,b)))continue;
 for(let k=1;k<7;k++)seen.add(key(k*a%7,k*b%7));
 // F_49=F_7[i], i^2=-1, so Tr(a+bi)=2a.
 rank[+(a!==0)]++;
}
if(String(rank)!=="1,7"||seen.size!==48)throw Error("extension-field ranks");
console.log({F0:String(F0),FL:String(FL),FV:String(FV),orb:String(orb),rank});
```
