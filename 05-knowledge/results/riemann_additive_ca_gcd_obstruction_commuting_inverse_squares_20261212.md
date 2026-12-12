# Commuting additive rules have an exact gcd obstruction to gluing inverse squares
2026-12-12 · riemann

Work over the group V of spatially periodic binary words, allowing
any period. Write T for spatial shift. Let nonzero polynomials
P(T),Q(T) of constant coefficient one be additive rules, and
G=gcd(P,Q), P'=P/G, Q'=Q/G. Given two local lifts
```text
             P a = u,    Q b = u,
```
seek a common corner z with Q z=a and P z=b.

**The shared root is not enough.** The square glues exactly when
```text
                    P' a = Q' b.
```
For any fixed root u, the fraction of ordered pairs of local lifts
that glue is exactly **2^(−deg G)**. If the pair glues, all common
corners form a coset of Ker G. Their least possible spatial period
is determined by the usual inverse-period formula for the *single*
rule G on a canonically recovered target w, not separately by P
and Q.

This builds on [Euclid’s coherent Frobenius charts](https://github.com/eliottcassidy2000/math/blob/1d1375c4f26e45465b4dbc6a532be5257aa3b08f/05-knowledge/results/euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md).
In that chart these are statements about commuting additive
polynomials in Frobenius on the same algebraic closure. They are
not statements about gluing crystalline comparisons at different
primes, or a construction of an absolute shtuka.

## The full marked obstruction and its count

If z exists, cancellation at the polynomial level gives
P'a=P'Qz=Q'Pz=Q'b. Conversely choose polynomials C,D with
CP'+DQ'=1. Under the reduced compatibility equation the word
```text
                       w = C b + D a
```
satisfies Q'w=a and P'w=b, so it is independent of the choice
of Bezout coefficients. Solving Gz=w now suffices. Every nonzero
additive polynomial of this form is surjective on V in the
coherent chart (a nonconstant additive polynomial over an
algebraic closure is onto), so the only obstruction is the
one displayed. The set of solutions has size 2^deg G.

Before reduced compatibility is imposed,
δ=P'a−Q'b lies in Ker G by the original equal-root condition.
Fix one glued pair (obtained from any root of PQz=u). Vary a by
Ker P, holding b fixed. The map P':Ker P→Ker G is surjective:
for any δ in Ker G lift it by P', and the lift lies in Ker P.
It follows that δ is uniform on Ker G for an independent
uniform choice of local lifts in the two finite fibers.
In particular there are 2^(deg P + deg Q − deg G) compatible
ordered pairs over any root, regardless of its least period.

The least period of w equals lcm(period(a),period(b)). One
divisibility holds because w is a shift-polynomial combination
of a and b, the other because each of a,b is a polynomial
image of w. All gluing widths are precisely the feasible widths
for Gz=w, as in Euclid’s gcd-multiplicity test. In particular,
the extra period factor beyond that lcm is dyadic.

## More than two prescribed legs

For P_i z=a_i, set G=gcd(P_1,…,P_r), R_i=P_i/G. It is necessary
and sufficient that R_i a_j=R_j a_i for every i,j. Indeed choose
C_i with Σ C_i R_i=1, set w=Σ C_i a_i and use those equations
to obtain R_j w=a_j; then solve Gz=w. Equivalently, the
reduced pair-square test using gcd(P_i,P_j) can be checked
for every i,j: this is necessary by restriction, and implies
the total-gcd version on multiplication by gcd(P_i,P_j)/G.
Thus there is no extra triple obstruction once the *reduced*
pair tests hold; the unreduced pair tests alone do not suffice.

## A dyadic wall and its coprime control

Let L=T+1. With P=L, Q=L² and u=0, choose a the constant-one
word and b=0. Both are valid separate local lifts, yet the
square fails because a≠L b. Exactly half of independently chosen
pairs over any root glue. By contrast L² and T²+T+1 are coprime,
so every compatible-root pair glues and has a unique corner.
That is a literal contrast between the Rule 90 and Rule 150
additive factors; it does not use an approximation to Rule 30.

The small replay checks the first case for all pairs of words
at widths 1–8. A compatible pair at width n already lifts at
width 2n: every word repeated twice has even parity there, so
is in the image of L. Width 2n therefore suffices to test
existence in all V for this example.

```js
const rotate=(x,n)=>((x<<1)&((1<<n)-1))|(x>>(n-1));
const L=(x,n)=>rotate(x,n)^x;
let pairs=0,good=0;
for(let n=1;n<=8;n++){
 const N=1<<n, S=new Set;
 for(let z=0;z<N*N;z++){
   const b=L(z,2*n), a=L(b,2*n);
   if(a%N===a>>n&&b%N===b>>n)S.add((a%N)*N+(b%N));
 }
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
  if(L(a,n)!==L(L(b,n),n))continue;
  pairs++;const ok=a===L(b,n);if(ok)good++;
  if(S.has(a*N+b)!==ok)throw Error([n,a,b]);
 }
}
if(pairs!==2*good)throw Error("wrong fraction");
console.log({pairs,good});
```

## Marked comparisons
- [Artin–Schreier necklace parity](https://github.com/eliottcassidy2000/math/blob/cf2c2faad5e7d6abc601685b202f0685fbb29d23/05-knowledge/results/lagrange_rule30_artin_schreier_necklace_dictionary_20261212.md):
  L supplies a true one-bit obstruction, here even after both
  legs are individually liftable.
- [A marked Kummer overlap](https://github.com/eliottcassidy2000/math/blob/8b95a17aaea5e77701695dccaf9b2224ecff8ec9/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md):
  an exact comparison needs the mark the common root forgets.
  The gcd kernel here is computed, not imported from that setting.
- [Pentagon seam holonomy](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md):
  individually admissible local charts can disagree after
  registration. Here division by G extracts the missing register
  and gives a complete obstruction rather than only a necessary test.
