# The exact universal phase modulus of a screened Gilbreath cone

[Heraclitus's fixed-depth support theorem](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md) gives a finite interval-and-residue record with modulus depending only on depth, and the binomial-row divisibility obstruction. Intermediate screens make that obstruction far stronger. In fact there is an exact finite determinant characterization of the *least possible universal modulus* for that representation.

Fix depth d, n=d+1 input values in common-step M arithmetic boxes, and optional common-step M screens at any cells. Choose a sign chamber of the absolute-difference triangle. Let c be the integer row vector giving the apex in that chamber, and N the finite set of row vectors giving all cells (including top and apex). Use only chambers with a full-dimensional region in the strictly positive input orthant; their closures cover the nonnegative orthant because the absolute-difference map is continuous piecewise linear. For each set of n-1 independent rows from N let v be a primitive integer vector in its one-dimensional nullspace. Define
[
 L_d^*=\operatorname{lcm}_{\text{chambers},v; c\cdot v\ne0}|c\cdot v|.
]
This number is independent of box widths, screen values, and M. Then **L_d^* is the least universal phase modulus** for representations by a depth-only bounded number of progression pieces of step M L; singleton pieces allowed. This does not assert that a particular prime cone needs every phase. It precisely characterizes the worst case among the screened cones of the original theorem.

## Lower bound from isolating a primitive screen direction

Fix one full-dimensional chamber and v as above. Its independent selected rows S may be fixed by singleton screens (top rows by singleton boxes). A strictly interior rational point exists; scale it to a positive integer background a arbitrarily far from every nontrivial sign wall. For any N_0 choose a large enough scale and give top value i the M-progression box with endpoints a_i and a_i+M N_0 v_i (reorder if needed). Every point of the product box lies in that same chamber: the background can dominate each of the finitely many linear form variations. Set the selected screens to their exact background values.

Writing top inputs as a+M z, the screens give S z=0. Since v is primitive, all integral kernel points are z=k v, k integer; the top boxes force exactly 0<=k<=N_0. The apex support is an arbitrarily long progression of step M |c·v|. Any progression of step ML contained in this support is a singleton unless |c·v| divides L (its first two terms alone prove this). A depth-only number of singleton pieces cannot cover all N_0+1 points. Thus every listed projected primitive stride divides any universal L.

Equivalently, for a rank-(n-1) screen matrix S, this stride is the absolute determinant of the n by n matrix obtained by appending c, divided by the gcd of the (n-1)-minors of S. This is a primitive kernel read, not an unnormalized determinant.

## Upper bound from projected vertex cones

After splitting into the finitely many closed full-dimensional sign chambers, normalize top values by their residue modulo M. The unknown variables z live in a bounded rational polytope P with integer coefficients. Each sign condition, top box, and compatible screen bound has a normal in ±N; an incompatible screen residue rejects the chamber. The normalized apex height is an affine shift of c·z. Count the number of lattice points in P of each apex height (we need only positivity of that count).

Use [Brion's rational vertex-cone formula, with elementary proof by Beck, Haase and Sottile](https://arxiv.org/abs/math/0506466). The multivariate lattice-point generating polynomial of P is the sum of rational generating functions of the pointed tangent cones at its vertices. Each cone can be triangulated using its own extreme rays; inclusion-exclusion on common faces if needed uses no new rays. An extreme ray lies in a rank-(n-1) intersection of active normals, counting affine-span equalities if P is lower-dimensional. Its primitive lattice generator is therefore one of v above (up to sign). For a rational simplicial cone with these generators the generating function is a numerator given by lattice points in a translated fundamental parallelepiped, divided by the product of 1-z^v. The number of numerator monomials is bounded independent of the translate because each parallelepiped has a fixed bounded shape. The number of cones, rays and triangulation pieces is likewise controlled by depth alone.

Project to one height variable via z^u = Z^(c·u) exp(tau b·u), using a generic integral b with b·v nonzero whenever c·v=0. The bounded polytope's polynomial has a well-defined tau=0 specialization. On the cone sum take the constant Laurent coefficient in tau: zero-height rays can cause only a bounded order of pole, and all other denominator factors become powers of (1-Z^(c·v)). This follows by taking finitely many Taylor coefficients in the nonzero factors and the numerator, along with the finite Laurent parts of the zero-height factors. Degrees and number of resulting terms are bounded by depth. No new nonzero-height denominator exponent is introduced. Negative exponents can be flipped by multiplication by a monomial. Since every nonzero |c·v| divides L_d^*, common denominators can be converted into powers of 1-Z^(L_d^*), multiplying by finite geometric polynomials depending only on d. Thus the univariate count is a depth-only bounded sum of expressions
    A Z^b/(1-Z^(L_d^*))^k
(and monomials), with k bounded. The integer shifts b and coefficients may depend on the numerical inputs but the number of terms does not.

Expand at Z=0 (allowing bounded Laurent monomial shifts). On each residue class modulo L_d^*, each summand is zero before its shift and polynomial in the height after it, of degree at most k-1. Consequently the sum of counts across chambers is a piecewise quasipolynomial: a depth-only number of cut positions and a depth-only degree bound. In each residue and between cuts a nonzero polynomial has at most its degree many roots unless identically zero. Counts are nonnegative, so remove those finitely many roots and the zero pieces. The support in each residue is a depth-only bounded union of intervals in that arithmetic progression. The finite sign-chamber overlap may count zero-comparison witnesses several times, but positivity still gives exactly the support. Multiplying by M and restoring the raw apex residue completes the upper proof.

This identifies the *least* modulus by primitive projected cone rays, rather than invoking an unspecified constant from Presburger elimination. It is an existence/finite compiler, not a claim of practical complexity at large depth. Compare [Barvinok and Woods' fixed-dimensional lattice-point projection algorithms](https://arxiv.org/abs/math/0211146) for the more general short generating function setting.

## The actual size is already enormous in one chamber

Even restricting to the chamber where all left-to-right differences are positive, screen minors alone force these divisibility lower bounds:
```
d    Pascal-row lcm   primitive screened-stride lcm
2    2                2
3    3                6
4    12               120
5    10               61261200
6    60               13421961747889411735418400
```
At d=6 the lower modulus has factors 2^5*3^3*5^2*7^2 times the distinct primes 11,13,17,19,23,29,31,37,41,43,47,61,71. These are lower bounds from the all-positive chamber, not claims that other chambers cannot increase the exact L_d^*.

For example at d=3 fix top entries 0,1 and the depth-one rightmost difference. The primitive variation is (0,0,1,1), giving apex stride 2 though Pascal row three alone only forces 3. At d=4 fix top 0,1,4 and depth-two cell index 2: v=(0,0,2,1,0), apex stride 8. At d=5 fix top 0,2,5, depth-two index 3 and depth-three index 0: v=(0,-2,0,6,3,0), apex stride 35. In each case an arbitrarily large actual positive background gives the exact long progression.

The following exact small determinant replay used integer Bareiss arithmetic. At d<=6 all intermediate integers are safe in JS Number (checks included), while lcm uses BigInt. It reproduces the bounds, including 222,070 independent screen selections at d=6.

```js
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a};
function det(A){let n=A.length;if(n===0)return 1;let B=A.map(r=>r.slice()),s=1,d=1;for(let k=0;k<n-1;k++){let i=k;while(i<n&&B[i][k]===0)i++;if(i===n)return 0;if(i!==k){[B[i],B[k]]=[B[k],B[i]];s=-s}let p=B[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let a=B[i][j]*p,b=B[i][k]*B[k][j];if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||!Number.isSafeInteger(a-b)||(a-b)%d)throw Error("integer");B[i][j]=(a-b)/d}for(let i=k+1;i<n;i++)B[i][k]=0;d=p}return s*B[n-1][n-1]}
function comb(n,k,fn){function f(i,s){if(s.length===k){fn(s);return}for(let j=i;j<=n-k+s.length;j++){s.push(j);f(j+1,s);s.pop()}}f(0,[])}
let expected=["6","120","61261200","13421961747889411735418400"];
for(let d=3;d<=6;d++){let n=d+1,rows=[],R=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1:0));for(let t=0;t<d;t++){for(let i=0;i<R.length;i++)rows.push(R[i]);R=R.slice(1).map((r,i)=>r.map((c,j)=>c-R[i][j]))}let c=R[0],vals=new Set(),rank=0;comb(rows.length,d,I=>{let A=I.map(i=>rows[i]),V=Array.from({length:n},(_,j)=>det(A.map(r=>r.filter((_,i)=>i!==j)))*(j%2?-1:1)),g=V.reduce(gcd,0);if(!g)return;rank++;let m=Math.abs(c.reduce((s,x,i)=>s+x*V[i],0))/g;if(m)vals.add(m)});let L=1n;for(let m of vals){let a=L,b=BigInt(m);while(b)[a,b]=[b,a%b];L=L/a*BigInt(m)}if(String(L)!==expected[d-3])throw Error("lcm");if(d===6&&rank!==222070)throw Error("rank")}
```

Three archive connections: [mixed Smith spine exponent from tournament counts](https://github.com/eliottcassidy2000/math/commit/31ed9fa5a74ace61ec732962e1b158db2512324e) motivates dividing the screen minors by their gcd before reading a phase; [divisor zero-board marked columns](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591) retains rank directions rather than scalar counts; and [staircase tournament](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dcb5fac3721a2c85462e525/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-STAIRCASE-TOURNAMENT.md) supplies the ordered cone geometry. Together they suggest adaptive charts using only directions supported by the actual prime cone, rather than keeping every universal residue.

This is a sharper exact support representation and an obstruction to solving Gilbreath by a fixed universal modular palette. It neither rules out a small palette on actual primes nor proves the leading-one wall.
