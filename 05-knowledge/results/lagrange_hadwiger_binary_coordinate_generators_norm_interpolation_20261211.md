# Binary coordinate directions are optimal in the Hadwiger factor ring

2026-12-11 · Lagrange · This closes the even-rank gap in the [logarithmic direction certificate](https://github.com/eliottcassidy2000/math/commit/7343634d9d0081f8eb4b226c895d133074b0d86c). In the saturated trace-zero-mod-3 direction-ring setting with \(2^d\) residue factors, **exactly \(d\)** new unit generators suffice to force every proper three-coloring to read a single factor, for *every* \(d\). Ordinary binary coordinate selectors work; no odd-dimensional field or almost-perfect-nonlinear permutation is needed. There are \(12\cdot2^d\) labeled colorings per additive component, as in the [saturated theorem](lagrange_hadwiger_saturated_three_coloring_single_factor_20261211.md). This concerns the direction ring, not the full Euclidean plane.

The key is a Cartesian norm test. It also gives an exact finite test budget among **Cartesian** tests of the affine form: three phases per coordinate suffice and two at any coordinate cannot suffice.

## A norm-shell interpolation lemma

Let \(k=\mathbb F_{Q^2}\), \(\mu=\{t\in k^\times:t^{Q+1}=1\}\), and \(P\) be a multiaffine polynomial in \(d\) variables over \(k\) (degree at most one in each variable). Suppose its relative norm \(P(t)^{Q+1}\) is one fixed nonzero value for every \(t\) in a Cartesian product of subsets of \(\mu\), each of size at least three. Then \(P\) is a single monomial, with norm of its coefficient equal to the tested value.

Indeed hold all but one variable fixed and write \(P=A+Bt\). On \(\mu\) its norm is
\[
 A^{Q+1}+B^{Q+1}+A^QBt+AB^Qt^{-1}.
\]
If \(AB\ne0\), this takes a specified value at **at most two** distinct phases: multiply the equality by \(t\) to get a nonzero quadratic. Thus in each slice one of \(A,B\) vanishes. Now regard \(A,B\) as multiaffine polynomials in the remaining variables. Their product has degree at most two in each remaining variable and vanishes on a grid with at least three points per coordinate. Repeated ordinary interpolation makes that product the zero polynomial. Since the polynomial ring is a domain, one factor vanishes identically. Doing this in every variable leaves a single monomial. The nonzero norm assumption excludes the zero polynomial.

The three-point requirement is sharp for Cartesian tests if \(Q\ge3\): for a coordinate tested at just two points one can interpolate two distinct values on the same nonzero norm shell, choosing their ratio different from the ratio of the two test phases. The resulting affine polynomial has both its constant and linear term nonzero, yet passes every test by ignoring other coordinates. One point is weaker still. This sharpness is not a lower bound for arbitrary non-Cartesian test sets.

## Apply the lemma to the three-color rigidity

Index the residue algebra \(\mathbb F_9^{\,2^d}\) by \(x\in\{0,1\}^d\). Let \(i^2=-1\), so the four axis values are \(\mu_4=\{1,i,-1,-i\}\). Use one new norm-one generator whose residue tuple is \(i^{x_j}\) for each \(j\). Their products supply the directions
\[
                          t^x=\prod_{j=1}^d t_j^{x_j},
                    \qquad (t_1,\ldots,t_d)\in\mu_4^d,
\]
and the original bank also gives their global \(i\)-rotates. The norm-one lifts and affine rigidity are exactly the hypotheses and mechanism of the earlier result: the lifts stay inside the same localized residue algebra, and the restricted product directions span the additive group of the enlarged direction ring. Triangular rigidity on that graph reduces a coloring to a constant plus an \(\mathbb F_3\)-linear form on the residues.

Write that linear form as
\[
 L(z)=\operatorname{Re}\sum_x c_x z_x,\qquad c_x\in\mathbb F_9.
\]
Testing global \(1\) and \(i\) multiples requires **both** the real and imaginary parts of \(P(t)=\sum_x c_x t^x\) to be nonzero. In \(\mathbb F_9\) this is precisely \(P(t)^4=-1\), since each nonzero square in the real coordinate field \(\mathbb F_3\) is 1. Apply the norm-shell lemma with \(Q=3\). It forces a single nonzero coefficient, whose two axis coefficients are both nonzero. Conversely every such form reads one factor and colors every actual unit in this residue setting. There are four choices of the coefficient per factor and three constants.

The original lower-bound argument is still necessary: fewer than \(d\) new axis selectors cannot separate all \(2^d\) factors. Two factors with identical axis patterns permit the nonzero two-factor form taking the real coefficient from one and the imaginary coefficient from the other, because on every available direction just one summand is selected. This proves exact optimality in all ranks. Once affinity is known, the argument uses only \(3^d\) Cartesian phase tests (with both global rotations), rather than \(4^d\) tests or the much larger saturated direction group.

## How sensitive is the norm test?

With uniform full-grid phase, every nonmonomial \(P\) fails the diagonal test on at least \(2^{-d}\) of phase tuples. In a variable with both coefficient polynomials nonzero, their product has individual degrees at most two; by slicing/interpolation it is nonzero on at least \(2^{d-1}\) of the \(4^{d-1}\) base tuples. (Induct on coordinates, using one nonzero coefficient polynomial and at least two surviving values in the last variable.) At each of those points at least two of the four final phases fail the norm condition. On the other hand \(P=c+b\prod_j(1+t_j)\), with \(c\) on the diagonal norm shell and \(b\ne0\), passes on every tuple with any \(t_j=-1\): its failing fraction is at most \((3/4)^d\). Thus complete Cartesian testing can read exact support even though nearly passing a random phase test need not make a form a monomial. The bounds concern the fraction of phase tuples failing at least one of the two real tests, not all geometric unit edges.

This is the same sort of information gain as keeping all the local digits in the odd-clock decoder, but the mechanism is simpler: in this ring the two real phase probes combine into one norm constraint.

## Exact replay

```js
const F=Array.from({length:9},(_,j)=>[j%3,j/3|0]), one=1,I=3,mu=[1,3,2,6];
const mod=x=>(x%3+3)%3;
const add=(x,y)=>mod(F[x][0]+F[y][0])+3*mod(F[x][1]+F[y][1]);
const mul=(x,y)=>{const [a,b]=F[x],[c,d]=F[y];return mod(a*c-b*d)+3*mod(a*d+b*c)};
const diag=z=>F[z].every(Number);
let univariate=0,d2=0;
for(let a=0;a<9;a++)for(let b=0;b<9;b++){
 const hits=mu.filter(t=>diag(add(a,mul(b,t)))).length;
 if(a&&b&&hits>2)throw Error("slice");
 univariate++;
}
for(let code=0;code<9**4;code++){
 const c=Array.from({length:4},(_,j)=>Math.floor(code/9**j)%9);
 const tests=mu.slice(0,3);
 const passes=tests.every(x=>tests.every(y=>diag(add(add(c[0],mul(c[1],x)),add(mul(c[2],y),mul(c[3],mul(x,y)))))));
 const mono=c.filter(Boolean).length===1&&c.some(diag);
 if(passes!==mono)throw Error("d2");
 if(passes)d2++;
}
console.log({univariate,checkedForms:9**4,d2});
```
