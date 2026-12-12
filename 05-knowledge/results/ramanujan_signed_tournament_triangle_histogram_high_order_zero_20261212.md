# The signed triangle histogram has a zero of exact order d

**PROVED for the expected unmarked middle-cut deck.** At order d+2, compare the q and −q antipodal populations with the middle cut and opening-sign product P. Group the expected deck by the number of cyclic triangles. Its lower power moments all vanish: the first nonzero signed moment is number d, with value 2(−1)^d(d!)² qP. This is substantially later than the nonzero difference in the count of boards with exactly one triangle. The result uses transitive row interiors and any common exchangeable, word-independent column interior as in [Weil’s deck pushforward](https://github.com/eliottcassidy2000/math/commit/05f39dc52b52ff9bab08fc791a682066e5a83e28), not arbitrary deterministic completions.

## 1. Threshold for polynomial observers

For a word y=(y₀,…,y_d) of d+1 signs write b_i=(−1)^(d−i) binom(d,i). Divide out qP. The signed weight of y is

    w(y) = (∏ y_i) Σ_i b_i y_i.

In the pushforward all changing contributions can be taken to have exactly one column. The triangle count is I(y)=#{(i,j): i<j, y_i=−1, y_j=+1}. Write n=d+1, S=Σy_i, t_i=(2i−d)/4. Expanding the indicators gives

    I = C+L,   C=(n²−S²)/8,   L=Σ_i t_i y_i.

Let W_m=Σ_y w(y)I(y)^m. In the group algebra with y_i²=1, W_m is 2^n times Σ_i b_i multiplied termwise by the coefficient of ∏_(j≠i)y_j in I^m. In a term C^(m−ℓ)L^ℓ, that coefficient is homogeneous of degree ℓ in the t variables and symmetric in the other d variables (all but t_i). Express symmetric polynomials in elementary symmetric functions of those other variables. The identity

    e_j(t excluding i) = Σ_(k=0)^j (−t_i)^k e_(j−k)(all t)

turns each coefficient into a polynomial in t_i of degree at most ℓ, with the same symmetric parameters for every i. Since t_i is affine in i, the alternating binomial sum vanishes for ℓ<d, by the dth finite difference. In particular W_m=0 for all m<d.

At m=d only L^d can remain. Its coefficient on the target monomial is d! ∏_(j≠i)t_j=d! e_d(t excluding i), with leading coefficient d!(−1)^d in t_i. The step in t_i is 1/2, so Σ_i b_i t_i^d=d! 2^(−d). Hence

    W_d = 2(−1)^d(d!)².

Multiplying by qP gives the expected signed gap. No smaller-degree polynomial of cyclic-triangle count can detect the sign at this deck order. If the middle cut fails, the entire expected deck difference vanishes by the earlier pushforward, not just these moments.

## 2. The next moment and the histogram polynomial

At m=d+1 terms with fewer than d linear factors still die. The term L^(d+1) has the wrong parity in the y variables. It remains to use one C and d factors of L (with binomial coefficient d+1). Write C=n(n−1)/8−Σ_(a<b)y_a y_b/4. Put E_i=e_d(t excluding i). The constant C contributes n(n−1)d!E_i/8. Terms where L^d has d distinct odd variables contribute −d!Σ_(j≠i)E_j/4: the quadratic factor exchanges the missing index from j to i. Up to terms annihilated by the finite difference, this is +d!E_i/4.

In the remaining terms L^d has d−2 odd indices: exactly two more exponents beyond those first powers. A pair {a,b} disjoint from i restores the target monomial. With J={i,a,b}, the coefficient from L^d is

    d! (∏_(j not in J) t_j)
          [(1/6)Σ_all t_j² + (1/3)Σ_(j in J)t_j²].

This follows by placing the two extra powers either on a missing index (factor 1/2) or on a present index (factor 1/6). The all-variable sum is constant across i and killed after multiplying by e_(d−2)(other t). The sum of the other terms over a,b, before its factor 1/3, is

    t_i² e_(d−2)(other t) + e₁(other t) e_(d−1)(other t) − d E_i,

whose highest t_i coefficient is (2−d)(−1)^d. Including the factor −1/4 from C, the leading coefficient relative to the L^d case is n(n−1)/8+1/4−(2−d)/12. Therefore

    W_(d+1) / W_d = (d+1)²(3d+2)/24.

Equivalently for G_d(z)=Σ_y w(y)z^I(y), the exact factorization and first two nonzero local terms are

    G_d(z) = (1−z)^d R_d(z),
    R_d(1) = 2d!,
    R_d'(1) = 2d! (3d−1)(d−2)/24.

Use falling-factorial moments to pass from W to derivatives: G_d^(d+1)(1)=W_(d+1)−binom(d+1,2)W_d. This is divisibility of a signed *counting polynomial*, not a statement that each individual class first differs at d triangles.

For a polynomial-time symbolic form, set u_i=z^i and e_j=e_j(u). With m positive signs at positions i₁,…,i_m, the inversion count is Σ i_j−binom(m,2). Pinning one of those indices replaces the ordinary elementary-symmetric count by e_(m−1)(u excluding i); this is the one-mark version of the [finite q-binomial product](https://dlmf.nist.gov/17.2#iii). Summing over the marked index gives a second direct factorization:

    G_d(z) = 2 Σ_(m=1)^n (−1)^(n−m) z^(−binom(m,2))
                 Σ_(k=1)^m (−1)^(k−1) e_(m−k) (z^k−1)^d.

It follows by expanding u_i e_(m−1)(u excluding i) and using Σ_i b_i u_i^k=(z^k−1)^d. Apparent negative powers cancel in the word sum.

The [October electrical metagraph archive](electric_metagraph_20261021_hodge_kirchhoff_determination_consecutive_ports.md) distinguishes triangle information from incidence; here even the full distribution of triangle counts suppresses every polynomial observer of degree less than d. No electrical or Hamiltonian-metagraph operator is applied. The relevant transfer is to ask for the nullspace of an observable before trying to reconstruct the carrier.

**Replay and next test.** Exact word enumeration for every d=2,…,15 checks the two formulas and repeated division by 1−z. It finds that the quotient R_d(z) has nonnegative coefficients at every checked d (for d=5 they are 32,68,80,48,12). A positive divided-difference or matching interpretation of R_d is open; the finite arithmetic does not prove coefficient positivity.

```js
const bin=(d,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(d+1-i)/BigInt(i);return b;};
for(let d=2;d<=15;d++){
 const C=Array(d+2).fill(0n),bs=Array.from({length:d+1},(_,i)=>bin(d,i)*((d-i)%2?-1n:1n));
 let D=Array(1+Math.floor((d+1)**2/4)).fill(0n);
 for(let m=0;m<1<<(d+1);m++){
  let inv=0,minus=0,w=0n;
  for(let j=0;j<=d;j++)if(m>>j&1){minus++;w-=bs[j];}else{inv+=minus;w+=bs[j];}
  if(minus%2)w=-w;D[inv]+=w;
  for(let j=0,v=1n;j<=d+1;j++,v*=BigInt(inv))C[j]+=w*v;
 }
 const f=Array.from({length:d},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n), t=2n*(d%2?-1n:1n)*f*f;
 if(C.slice(0,d).some(Boolean)||C[d]!==t||24n*C[d+1]!==t*BigInt((d+1)**2*(3*d+2)))throw Error(JSON.stringify(C.map(String)));
 for(let k=0;k<d;k++){
  let z=0n;D=D.map(x=>z+=x);if(D.pop()!==0n)throw Error("factor");
 }
 if(D.some(x=>x<0n))throw Error("nonnegative remainder fails at "+d);
 const s=D.reduce((a,b)=>a+b,0n), t1=D.reduce((a,b,i)=>a+BigInt(i)*b,0n);
 if(s!==2n*f||24n*t1!==s*BigInt((3*d-1)*(d-2)))throw Error("derivative");
 console.log(d,String(C[d]),D.length);
}
```
