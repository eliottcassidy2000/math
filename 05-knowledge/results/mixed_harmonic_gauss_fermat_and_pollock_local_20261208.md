# What the mixed harmonic actually buys: two lattice channels and five cubic tests

December 8, 2026. New exact local statements and proof obstructions. This continues the [4/3 lattice atlas](https://github.com/eliottcassidy2000/math/blob/4f0dc9603359b757d4ea91b276afb054845f81d9/05-knowledge/results/hexagonal_four_thirds_pollock_cubic_prime_gate_20261208.md) and the [41-path contact table](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md).

## 1. Do not turn three readings of 4/3 into one theorem

On the physical table \(\begin{pmatrix}27&6\\6&2\end{pmatrix}\), retaining 27 and the two single arms forces a rank-one prediction of \(36/27=4/3\) for the last entry. The actual value 2 has surplus \(2/3\) and odds ratio \(2/(4/3)=3/2\). Rank one would have determinant zero; the determinant is 18. This is a conditional factorization about contact indicators, not a matrix multiplication exponent.

For the unit triangular lattice \(L=\mathbb Z[\omega]\), \(\omega^2+\omega+1=0\), the old squared reciprocal scale is \(4/3\), and centered odd Collatz has multiplier \(3/2\), whose squared scale is \(9/4\). Writing \(\delta=1+2\omega\), one really has \((3/2)L^*=-\delta L\), of index three in \(L\). In the tournament matrix model, a cyclic three-block count is instead \(\operatorname{tr}(ABC)\), which depends on knowing which contacts agree at the shared index; it does not factor as a product of three separate counts. These are three precise mechanisms. The square of the Collatz multiplier is not an argument about the complexity of matrix multiplication.

The regular tiling curvature ledger depends on \(\kappa=1/p+1/q-1/2\) for Schläfli type \(\{p,q\}\). Its flat \((3,6),(4,4),(6,3)\) are exactly the triangular, square, hexagonal tilings. Positive curvature leaves \((3,3),(3,4),(4,3),(3,5),(5,3)\), the Platonic types; negative curvature gives the hyperbolic range. The classification is a finite consequence of the local angle inequality, and cannot by itself bound the number of constructible odd polygon sizes. There is no implication from five positive curvature types to exactly five Fermat primes.

## 2. A faithful harmonic replacement for the Gauss disk error

Let \(N_L(R)\) count \(z=a+b\omega\) in the radius-\(R\) disk and \(E_L(R)=N_L(R)-2\pi R^2/\sqrt3\). In \(\delta L\) one has \(a+b\equiv0\bmod3\), and the other two cosets have the same disk count by negation. With \(\zeta^3=1\), \(\zeta\ne1\), put
\[
 S_L(R)=\sum_{|a+b\omega|\le R}\zeta^{a+b}
       =\frac{3N_L(R/\sqrt3)-N_L(R)}2.
\]
The last equality uses \(N_{\delta L}(R)=N_L(R/\sqrt3)\), not an unproved independence approximation. The area terms cancel. Reverse the decimation to get
\[
 E_L(R)=2\sum_{j\ge1}3^{-j}S_L(3^{j/2}R).
\]
The residual \(3^{-j}E_L(3^{j/2}R)\) tends to zero by the elementary area asymptotic. Similarly, on the square lattice the checkerboard character
\[
 S_\square(R)=\sum_{x^2+y^2\le R^2}(-1)^{x+y}
             =2N_\square(R/\sqrt2)-N_\square(R)
\]
satisfies \(E_\square(R)=\sum_{j\ge1}2^{-j}S_\square(2^{j/2}R)\). For either lattice and any \(\theta<2\), a bound \(O(R^\theta)\) for the single displayed signed sum is **equivalent** to the same bound for the unweighted disk discrepancy. This is a possible proof target preserving all the missing error information, but symmetry gives the identity, not cancellation in the signed sum.

## 3. All five Pollock families pass a much cheaper local test than their actual budgets

For every modulus \(m\ge2\), every residue is a sum of **two** values of any one of the tetrahedral, octahedral, icosahedral or dodecahedral polynomials, or of **four** cubes. These universal local budgets are sharp (use a prime with a nonsurjective cubic, and mod 9 for cubes). The four noncube coordinate families are considered separately; this is not a claim about the same two indices serving multiple polynomials.

**Proof for the four noncubes.** For \(p\ge5\) with cubic leading coefficient nonzero, translate and scale to \(f(x)=x^3+Ax+B\), with \(A\ne0\); before scaling the depressed linear coefficients are \(-1/6,1/3,1/6,-1/2\) respectively. Icosahedra at \(p=5\) are instead linear mod 5. The Eisenstein collision identity gives image size \((2p+\chi(-3))/3>p/2\) (the [earlier proof](https://github.com/eliottcassidy2000/math/blob/4f0dc9603359b757d4ea91b276afb054845f81d9/05-knowledge/results/hexagonal_four_thirds_pollock_cubic_prime_gate_20261208.md) subtracts \((p-\chi(-3))/3\) omitted values). Each output in the image has a regular preimage: a repeated root of \(f(x)-y\) must be double, and the other root is distinct and simple. Thus every target, written as a sum of two output values by the \(>p/2\) argument, lifts to every \(p^a\) by changing just one input.

At 2 use \(x=2u+1\) for tetrahedral, icosahedral, dodecahedral and \(x=u\) for octahedral. Each resulting integral 2-adic polynomial is affine bijective mod 2 and has odd derivative on the whole chart. At 3 use \(x=3u\) for tetrahedral and octahedral, and \(x=u\) for dodecahedral; these reduce to \(u\) mod 3 with derivative 1. Icosahedral mod 3 has image \(\{0,1\}\), each with a regular preimage (0 and 1), so two suffice and lift.

**Cubes.** At \(p=3\) four residues from \(\{-1,0,1\}\) cover mod 9, and choose at least one unit, even for the zero target. A unit cube can be altered at the next digit \(3^{j+1}\) by changing its input by \(3^j\), \(j\ge1\). At 2 one odd cube can lift a target after fixing another variable of the appropriate parity. For \(p\ge5\), if \(p\equiv2\bmod3\) cubes permute residues; if \(p\equiv1\bmod3\), their image \(C\) has \((p+2)/3\) elements and Cauchy–Davenport gives \(3C=\mathbb F_p\). Fix the fourth input at 1 for a guaranteed regular lift. Mod 9, three cubes miss \(4,5\). Combine local input residues by CRT, retaining an extra local digit where division by 2 or 3 occurs; taking representatives arbitrarily large preserves the congruences, but does not preserve their sum as an integer.

**The coupling is still visible locally.** For the depressed cubic, let \(t\) denote the target minus \(2B\). With \(u=x+y,v=x-y\) the pair equation is
\[
 u(u^2+3v^2+4A)=4t.
\]
The central fiber \(t=0\) is a line plus an Eisenstein conic, and its size is exactly \(2p-\chi(-3)-1-\chi(-3A)\). For \(t\ne0\), it has
\[
 p-1+\sum_{u\in\mathbb F_p}\chi\big((4tu-u^4-4Au^2)/3\big)
\]
points. The quartic has a simple root at 0, so the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives \(p+O(\sqrt p)\) (square factors only require bounded corrections). Hence the central residue has a real excess of order \(p\), despite every residue being hit by two terms. This is a specific cubic analogue of the extra joint paths in the 41 table, not a consequence of uniform independent marginals.

**The exact common information across the five shapes is a three-moment ledger.** Write \(T,O,C,I,D\) for the tetrahedral, octahedral, cubic, icosahedral and dodecahedral totals at the *same* indices \(x_i\). Then
\[
 \sum x_i=3O-2C,\quad
 \sum x_i^2=2T-2O+C,\quad
 \sum x_i^3=C,\qquad
 I=-5T+8O-2C,\quad D=-9T+12O-2C.
\]
If every shape is to hit the *same* \(N\) with that *same list* of nonnegative indices, even \(T=O=C=N\) forces \(\sum x_i^3=\sum x_i=N\). Thus each \(x_i\) is 0 or 1, and precisely \(N\) ones are necessary. One simultaneous **proof** might exist; one common bounded **witness list** cannot. This distinction is count-versus-arrangement at the level of all five shapes.

## 4. Fermat primality becomes a second point in a square shell, not a bulk count

For \(n\ge1\), \(F_n=2^{2^n}+1=A^2+1\) with \(A=2^{2^{n-1}}\). Every prime \(p\mid F_n\) splits in the Gaussian integers, because \(-1\) is a square mod \(p\). And \(F_n\) cannot be a proper perfect power: an even power is a square, excluded between consecutive squares; for an odd power \(b^e\) with \(e>1\), \(b^e-1=(b-1)(1+b+\cdots+b^{e-1})\) has an odd factor \(>1\), not a pure power of two.

If \(F_n=\prod p_i^{e_i}\) has \(r\) distinct primes, a primitive Gaussian representation must put the whole \(p_i^{e_i}\) into one of the conjugate factors, independently for each prime. After signs, exchange of coordinates, and global conjugation, there are exactly \(2^{r-1}\) primitive representations in the open square wedge. Thus a second primitive point on the very same shell is an **equivalent** certificate of compositeness. Locally \(2^r\) square roots of \(-1\) encode the same choices; comparing two roots other than global opposites yields a proper factor by a gcd. No fixed finite set of primes supplies this second point for all sufficiently large exponents: the Fermat numbers are pairwise coprime. Disk estimates with positive-power error also do not distinguish one wedge orbit from two on an individual shell.

For the **sixth Fermat number** \(F_5\), the two points are explicit:
\[
 F_5=65536^2+1^2=62264^2+20449^2.
\]
Indeed multiply \(2556+409i\) by \(25\pm4i\). The sign flip supplies two different Gaussian factorizations of the same norm \(641\cdot6700417\). [Elementary Fermat factor theory](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).

## 5. What remains

No proof that there are no further Fermat primes follows. For the figurate questions, the literal original icosahedral and dodecahedral budgets 13 and 21 are false; [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/html/2608.08019v1) prove the sharp corrected 15 and 22. Nine cubes are classical; [Brady](https://arxiv.org/html/1509.04316) proves seven octahedra for \(N>e^{10^7}\), not the full result; the five-tetrahedral goal also remains. The new local theorem says not to spend the next pass on another fixed congruence wheel. The missing tasks are **archimedean**: uniform control of the positive index sizes in Pollock, and a second Gaussian point on each prescribed exponentially large Fermat shell. The signed disk identities preserve exactly the disk error, but the Fermat question needs shell-level information the bulk discards.

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("replay failed");};
const values=[
 x=>x*(x+1)*(x+2)/6,x=>x*(2*x*x+1)/3,x=>x**3,
 x=>x*(5*x*x-5*x+2)/2,x=>x*(9*x*x-9*x+2)/2
];
for(const m of [8,9,25,27,49,81,125,243]){
 for(let j=0;j<5;j++){
  const list=[...new Set(Array.from({length:6*m},(_,u)=>values[j](u)%m))];let a=new Set([0]);
  for(let i=0;i<(j===2?4:2);i++)a=new Set([...a].flatMap(x=>list.map(y=>(x+y)%m)));
  ok(a.size===m);
 }
}
for(let R=1;R<=40;R++){
 let n=0,n0=0,m=0,m0=0;
 for(let a=-2*R;a<=2*R;a++)for(let b=-2*R;b<=2*R;b++){
  const q=a*a-a*b+b*b; if(q<=R*R)n++;if(3*q<=R*R)n0++;
  const s=a*a+b*b; if(s<=R*R)m++;if(2*s<=R*R)m0++;
 }
 let z=0,u=0;
 for(let a=-2*R;a<=2*R;a++)for(let b=-2*R;b<=2*R;b++){
  if(a*a-a*b+b*b<=R*R)z+=(a+b)%3===0?2:-1;
  if(a*a+b*b<=R*R)u+=(a+b)%2===0?1:-1;
 }
 ok(z===3*n0-n&&u===2*m0-m);
}
const F=4294967297;ok(F===65536**2+1&&F===62264**2+20449**2&&F===641*6700417);
console.log("local budgets, disk channels and Fermat F5 checks passed");
```
