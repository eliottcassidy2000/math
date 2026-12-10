# The cubic content exponent is sharp on contact-free Pollock lines

2026-12-10 · Lagrange. For a fixed rational line of centered five-by-five collision pencils with a fixed **projective direction** of the labeled entry differences, the generic algebraic content has degree at most three, provided no proper subset of that direction sums to zero. Equivalently, for primitive integer tuples on such a line, the pencil content is \(O_L(H^3)\). The [three-frame shallow family](pollock_discordant_arbitrarily_shallow_quadratic_content_20261210.md) attains the exponent under exactly these hypotheses, so a fourth large factor cannot be obtained merely by finding a four-degeneration line of this type. In fact the bound applies to **every rational collision line with no permanent shared entry or pair sum**: any common root canonically gives a fixed-difference chart by relabeling. The implied constant is not uniform in the line, and higher-dimensional families are not covered.

## Why the fixed-difference chart loses no contact-free line

A projective line is defined over \(\mathbb Q\); its ten tuple coordinates in a chosen rational basis are homogeneous linear forms. At a common zero of \(\lambda,\mu\) over the algebraic closure, match the two unordered tuples by some permutation and relabel \(Y\) accordingly. Then each of the five paired difference forms vanishes at that point. Unless the line is permanently diagonal, at least one form is nonzero, hence its zero is rational and the other difference forms are all scalar multiples of it. Thus \(X-Y=r d\) with rational \(d\) in the relabeled coordinates, even if the original labeling had no fixed difference direction. If there is no common zero, the homogeneous gcd is constant and the content is bounded on primitive points.

If any proper nonempty subset of \(d\) sums to zero, so does its complement. Since there are five indices, one of the two zero subsums has size one or two. But a zero singleton would give a shared entry for the entire line, and a zero pair would give the same pair sum on both sides for the entire line, directly from \(X-Y=r d\). A line with even one point that has neither type of contact therefore automatically satisfies the subsum hypothesis. No shared-gap restriction is used.

## Setup and simple degenerations

On the line \(L\) write \(X-Y=r d\), with \(d=(d_0,\ldots,d_4)\in\mathbb Q^5\), \(\sum d_i=0\), and \(r\) a nonzero homogeneous linear coordinate. Assume all nonempty proper subsums of \(d\) are nonzero. Both tuples have mean zero and their first three power sums agree, so
\[
 \prod_i(T-X_i)-\prod_i(T-Y_i)=\lambda T+\mu
\]
with homogeneous forms \(\lambda,\mu\) of degrees four and five on \(L\). A zero of both corresponds to equality of the two unordered tuples, even over the algebraic closure. The point \(r=0\) is always such a zero.

In the affine chart \(r=1\), an equality of unordered tuples gives a matching \(X_i=Y_{\pi(i)}\). The sum of the \(d_i=Y_{\pi(i)}-Y_i\) over each cycle of \(\pi\) is zero, so \(\pi\) is a five-cycle. It determines the tuple \(Y\) uniquely by cumulative sums around the cycle and the mean-zero condition. Its entries are distinct because any repeated pair would give a proper zero subsum. In particular every finite degeneration is among 24 specific **rational** centered points.

Every common zero is simple as a common factor, regardless of whether \(\lambda\) or \(\mu\) alone has a repeated zero. In the affine chart the velocities of \(X,Y\) along the line agree coordinatewise, say \(v_i\). The derivative of their polynomial difference can vanish identically at a matching only if \(v_i=v_{\pi(i)}\) for every \(i\), by evaluating that derivative at the five distinct roots. Since \(\pi\) is transitive and the velocities sum to zero, this would force the line velocity to vanish. At \(r=0\) the common tuple is \(Z\), and the derivative of the difference, in a chart with local coordinate \(r\), is
\[
 -\prod_i(T-Z_i)\sum_i \frac{d_i}{T-Z_i}.
\]
The residue at a distinct value \(z\) in the rational factor is the subset sum of the \(d_i\) indexed by that value's block. Every such block is proper: otherwise the centered tuple \(Z\) would be all zero, not a projective point of the line. Thus the derivative is nonzero even when some \(Z_i\) repeat.

## An exact Pfaffian test rules out three finite collinear points

Normalize one cycle to visit labels \(0,1,2,3,4\) in that order, by relabeling. Let \(w=(d_1,d_2,d_3,d_4)\), so \(d_0=-\sum w_i\). A nonempty proper zero subsum of \(d\) is equivalent to a nonempty zero subsum of \(w\), by taking complements if needed.

Use the four coordinates \(Y_i-Y_0\), \(1\le i\le4\); these are equivalent to centered \(Y\). Along a cycle starting at \(0\), the \(i\)-th such coordinate is \(d_0+\sum_{j\text{ before }i,\ j\ne0}d_j\). Relative to the reference cycle, reversing the order of \(i<j\) adds \(d_j\) at coordinate \(i\) and subtracts \(d_i\) at coordinate \(j\). Thus the difference of the two points is \(A w\), where the skew matrix \(A\) has upper-triangular entries the inversion indicators of the permutation of \(\{1,2,3,4\}\).

For any third point with matrix \(B\), collinearity would give \((B-uA)w=0\) for \(u\in\mathbb Q\setminus\{0,1\}\), since all the points are rational and distinct. For each of the \(\binom{23}{2}=253\) unordered choices \((A,B)\), use the identity \(\det M=\operatorname{Pf}(M)^2\) for a four-by-four skew matrix. Consequently \(u\) must be a root of a quadratic with integer coefficients, unless that polynomial vanishes identically. On every possible rational root in the nonidentical cases, the row space of \(B-uA\) contains one of the 15 nonempty subset indicator vectors \(h\). On each identically vanishing pencil, a single such \(h\) belongs to the row spaces of both \(A\) and \(B\), and it then belongs to every row space in the pencil by the wedge test below. Either way, \(h\cdot w=0\), a contradiction.

Here is the complete constant-size verifier (JavaScript, integer products throughout the checks; the square-root operation only tests the integer discriminants of quadratics of inversion indicators). For a nonzero skew form of rank two, \(h\) belongs to its row space iff \(h\wedge M=0\). The matrices \(A,B\) are distinct nonzero zero-one inversion vectors, so no \(B-uA\) is the zero matrix; when the Pfaffian vanishes it has rank two.

~~~js
const permutations = a => a.length
  ? a.flatMap((x,i) => permutations(a.filter((_,j)=>i!==j)).map(y=>[x,...y]))
  : [[]];
const ij=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const V=permutations([0,1,2,3]).map(p =>
  ij.map(([i,j])=>+(p.indexOf(i)>p.indexOf(j))));
const H=Array.from({length:15},(_,i)=>
  Array.from({length:4},(_,j)=>((i+1)>>j)&1));
const pf = v => v[0]*v[5]-v[1]*v[4]+v[2]*v[3];
const row = (v,h) =>
  [[0,1,2,0,1,3],[0,1,3,0,2,4],[0,2,3,1,2,5],[1,2,3,3,4,5]]
    .every(([i,j,k,a,b,c])=>h[i]*v[c]-h[j]*v[b]+h[k]*v[a]===0);
let all=0, ident=0, roots=0;
for(let i=1;i<24;i++) for(let j=i+1;j<24;j++){
  all++;
  const A=V[i],B=V[j],a=pf(A),c=pf(B);
  const b=pf(B.map((x,k)=>x+A[k]))-a-c; // a*u^2-b*u+c
  const check=(n,m)=>{
    if(n===0 || n===m) return;           // u=0,1 gives no third point
    const M=B.map((x,k)=>m*x-n*A[k]);
    if(pf(M)!==0 || !H.some(h=>row(M,h))) throw Error([i,j,n,m]);
    roots++;
  };
  if(a===0 && b===0 && c===0){
    if(!H.some(h=>row(A,h)&&row(B,h))) throw Error([i,j]);
    ident++;
  } else if(a===0) {
    if(b!==0) check(c,b);
  } else {
    const D=b*b-4*a*c;
    if(D>=0){
      const f=Math.floor(Math.sqrt(D));
      if(f*f===D){check(b+f,2*a); if(f) check(b-f,2*a);}
    }
  }
}
if(all!==253 || ident!==65 || roots!==15) throw Error([all,ident,roots]);
~~~

An independent bounded computation tested all 81,010 sorted primitive integral directions with entries in \([-33,33]\) satisfying the subset hypothesis, finding no triple of collinear finite degenerations. That bounded computation is not used in the argument.

## Arithmetic consequence and its scope

There are at most two finite common roots, and exactly one root at \(r=0\); all common roots are simple. Hence the homogeneous gcd \(G\) has degree at most three. Choose a saturated integral basis for the rational two-plane defining \(L\), and write its primitive integral points in that basis as coprime \((a,b)\). Divide both forms by the primitive integral form \(G\). The two residual forms have no common projective zero, so their common value divisor at coprime \((a,b)\) is bounded by a constant depending on the line: univariate Bézout after dehomogenizing in the two charts and clearing denominators gives identities with right sides nonzero constants times powers of \(a\) and of \(b\). Their common value divisor therefore divides a fixed integer. Since \(\max(|a|,|b|)\ll_L H\), the total content is \(O_L(H^3)\).

For the explicit cubic family the direction is \((-16,-10,-2,13,15)\), which has no proper zero subsum: for five zero-sum coordinates it suffices to rule out a zero singleton or an opposite pair. Its three distinct linear content factors attain the upper bound. What remains open here is any uniform estimate over varying lines or count of unrestricted Pollock collisions; lines carrying permanent shared entries or pair sums are a separate case.
