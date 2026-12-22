# Monic cubic planar Jacobians: exact Laurent response and full unbalanced image dictionary

2026-12-22 · weil. Work over C, J(P,Q)=P_x Q_u−P_u Q_x. Extends the [multi-shape two-sided zero cone](https://github.com/eliottcassidy2000/math/blob/765273628ab534a8ee6dc065aa54140418c8ba15/research/weil-keller-multi-shape-bottom-jet-top-wronskian-zero-cone.md) in a different direction: here P is monic in u but the lower two coefficients move arbitrarily. This is a restricted theorem, not the general planar Jacobian conjecture. The usual monic cubic Keller case is known as part of low-degree-in-one-variable results; the point here is an elementary exact *x-only image* and its graded dimensions.

## 1. Formal response identity in every monic degree

Let P monic in u with degree r≥2 and coefficients in C[x]. Set v=P^(1/r)=u+O(1) in C[x]((u^−1)); the formal inverse u(v)=v+O(1) exists with coefficients in C[x]. For a polynomial Q, regard it as a Laurent series in v, with coefficients polynomial in x. Chain rule gives

    J(P,Q) = −P_u (∂Q/∂x)|_v.

Since P_u has top term r v^(r−1), J belongs to C[x] iff every coefficient of Q at exponents j≥2−r in v is constant in x. Indeed the derivative then starts at v^(1−r) or later, so the product has no positive u powers and, being polynomial, lies in C[x]. Under that condition the output is −r times the derivative of the coefficient of v^(1−r). This is a complete formal criterion; no truncation hypothesis on Q.

In particular the nonnegative v coefficients are constant. If S is their finite polynomial, then Q is the polynomial part of S(v) at u=∞. If S includes a v^(kr) term, it merely contributes P^k and no bracket. Remove those terms freely.

Now specialize to the depressed monic cubic P=u³+a(x)u+b(x). Every monic cubic reduces to this by the polynomial shear u↦u−p_2(x)/3, of determinant1. For each integer j≥1 not divisible by3 define the tail coefficients of P^(j/3) by

    A_j=[u^(−1)] P^(j/3)
        =Σ_(2i+3l=j+1) (j/3)_(i+l,falling)/(i!l!) a^i b^l,
    B_j=[u^(−2)] P^(j/3)
        =Σ_(2i+3l=j+2) (j/3)_(i+l,falling)/(i!l!) a^i b^l.

For S(v)=Σ c_j v^j, Q=[S]_+ has removed tail T=A u^−1+B u^−2+..., A=Σ c_j A_j, B=Σ c_j B_j. Since P_x has degree at most1 in u, J(P,T) has nonnegative terms exactly −3A' u−3B'. Thus

    J(P,Q) ∈ C[x] iff A is constant,
    J(P,Q)=3 B' in that case.

This is the full image dictionary, including arbitrary linear combinations, not just one fractional power. The degree in u of the genuinely noncommuting part is the largest retained j.

## 2. Nonconstant a and b: generic zero image

Write d=deg a>0, e=deg b>0. Every multinomial coefficient in the displayed sums is nonzero because j/3 is not integral.

If 3d>2e (a dominates), the highest x-degree monomial in A_j has smallest l. For j=2k+1 its degree is (k+1)d; for j=2k its degree is (k−1)d+e. Each sequence is strictly increasing; they can collide only if e/d is integral. In this range that means e=d. Consequently when e≠d the A_j have distinct positive degrees. No nonempty constant-coefficient combination can be constant. The x-only image is zero.

If 3d<2e (b dominates), write j=3k+1 or 3k+2. The maximizing i is 1 or0 respectively, giving degrees d+ke or (k+1)e. They are all distinct since 0<d/e<2/3. Once again the x-only image is zero.

When e=d, write b=λa+h with λ≠0 and deg h<d. The highest A_j for odd j cannot cancel against a lower grade. For even j=2k it has the same leading degree as A_(2k−1) and no other earlier grade. If either grade is a multiple of3 it is unavailable; thus possible cancellation requires j≡2 mod6. After top cancellation of the terms a^(k−1)b and λa^k, the residual a^(k−1) h has degree (k−1)d+deg h. Every other monomial in the two highest grades drops by at least d (raising l by2 costs 3 a factors), and every smaller grade has degree at most (k−1)d. If h is nonconstant this residual cannot cancel. **Thus equal degree also has zero x-only image unless b is affine in a.**

## 3. Three exact nonbalanced image families

The image is a vector space, not asserted to be an ideal. The following gives its exact filtered dimensions and the leading degree of its canonical triangular basis, filtered by the greatest retained j ≤ N (commuting P powers ignored).

### b=λa+μ with a nonconstant, λ≠0

View A_j as polynomials in an indeterminate a. Their degrees are k+1 for odd j=2k+1 and k for even j=2k. In each positive degree choose the earliest admitted grade, omitting multiples of3. The degrees 1,2,3,... all occur, with a second grade precisely at j=6r+2, r≥0. The first representatives form a triangular basis modulo constants. For every duplicate choose S=v^j minus the unique linear combination of those earlier representatives which cancels A_j modulo constants.

This gives one x-only response per j=6r+2, and every x-only response is a linear combination of these (subtract the largest duplicate, then iterate). In each such response B_j has degree (j+2)d/2, since its highest power is a^((j+2)/2) with nonzero coefficient and all earlier B degrees are smaller. Thus the output degree is

    (3r+2)d−1, r=0,1,2,...

and distinct. The filtered image dimension is #{j≤N:j≡2 mod6}. This also gives an exact minimum nonzero x-only degree 2d−1, attained at j=2 using Q=u²+2a/3−2λu.

### b constant, a nonconstant

If b=0, the A_j vanish for even j and are nonzero pure powers of a for odd admitted j, all distinct. Thus retain exactly even j not divisible by3.

If b≠0, A_(2k+1) has leading power a^(k+1), A_(2k) leading a^(k−1). All its other powers differ from the leading exponent by multiples of3. Excluding j divisible by3, the possible degrees are exactly the nonnegative degrees 0 or1 mod3. Positive degrees first occur at odd grades and repeat at the corresponding later even grade; A_2 is constant. Thus reduction by earlier odd representatives in each mod3 support class constructs one response at every even grade j not divisible by3. There are no other response grades. For both b=0 and nonzero constant, maximal retained even j=2k has B degree (k+1)d, strictly bigger than any earlier B grade. Output basis degrees are

    (k+1)d−1, k≥1, 3∤k,

and filtered dimension #{j≤N:2|j,3∤j}. In particular no nonzero constant bracket.

### a constant, b nonconstant

When a=0, A_j is zero exactly for j≡1 mod3 (and is a nonzero monomial in b for j≡2); the allowed B_j for j=3k+1 have leading degree k+1 in b.

When a≠0 constant, A_(3k+1) has leading degree k in b, A_(3k+2) leading degree k+1. Thus each degree first occurs at j=3k−1 and repeats at j=3k+1, with A_1 constant. The same triangular subtraction gives precisely grades j=3k+1. B at such a grade has degree k+1 in b, larger than that of all earlier grades. Hence the whole x-only image is exactly

    b'(x) C[b(x)],

and the filtered image dimension #{j≤N:j≡1 mod3}. The equality follows because each of the basis outputs is b' times a polynomial in b of degree k with nonzero leading coefficient. This allows a constant nonzero bracket iff b is linear.

## 4. The balanced slope and consequence for constant Keller

For d=2D,e=3D>0, take the actual leading coefficients a0,b0 and R(w)=w³+a0w+b0. At each grade j the possible leading coefficients of A_j and B_j, of degrees (j+1)D,(j+2)D, are exactly [w^-1]R^(j/3) and [w^-2]R^(j/3). They cannot both vanish for j not divisible by3: if they did, the polynomial part G would have tail O(w^-3), hence R G'−(j/3)R'G would be a polynomial of negative degree, zero. Then G³/R^j is constant. As gcd(j,3)=1, R must be a polynomial cube; a depressed cubic with both a0,b0 nonzero is not a cube.

At the highest retained grade j of a nonzero response, the first leading coefficient must vanish (smaller grades contribute strictly smaller x degrees to A), so the second is nonzero. Its B degree (j+2)D cannot cancel against earlier grades. Therefore every nonzero balanced-slope output has degree (j+2)D−1≥2, even if the admissible grade spectrum is unknown. In fact j=1,2 have nonzero first coefficient here, so the first possible grade is at least4 and the output degree at least6D−1.

In all cases with a nonconstant, a nonzero constant bracket is impossible. If a constant and b nonconstant, section3 forces b linear, and P itself is a polynomial coordinate. Direct inversion is x=(P−u³−au−b0)/b1. Any Q with constant nonzero J is then linear in u modulo C[P] and gives a triangular automorphism in these coordinates. If both coefficients are constant, J=−P_u Q_x cannot be a nonzero constant. Thus **the monic-cubic-in-u Keller statement follows from two Laurent tails and degree arithmetic**, independently of a degree bound on Q. The full planar conjecture remains open.

## 5. Exact finite controls

In F_1009 the binomial formula and joint-rank formula rank(A',B')−rank(A') give the predicted filtered image dimensions for nine controls, all admitted grades <25 and checkpoints 40,50,70,80,89. This is 9·21=189 finite comparisons, plus 21 exploratory balanced comparisons, all zero in one sample. The proof is characteristic zero (these tests need not transfer at larger grades past the characteristic).

```js
const p=1009,mod=x=>((x%p)+p)%p;
const inv=x=>{let a=mod(x),b=1,k=p-2;while(k){if(k&1)b=b*a%p;a=a*a%p;k>>=1}return b};
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c};
const add=(a,b,c=1)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)+c*(b[i]||0)));
const der=a=>a.slice(1).map((x,i)=>mod(x*(i+1)));
function rank(rows){rows=rows.map(x=>x.slice());let n=rows[0]?.length??0,j=0;for(let i=0;i<n&&j<rows.length;i++){let k=rows.findIndex((r,l)=>l>=j&&r[i]);if(k<0)continue;[rows[j],rows[k]]=[rows[k],rows[j]];let q=inv(rows[j][i]);for(let t=i;t<n;t++)rows[j][t]=rows[j][t]*q%p;for(let l=j+1;l<rows.length;l++)if(rows[l][i]){let q=rows[l][i];for(let t=i;t<n;t++)rows[l][t]=mod(rows[l][t]-q*rows[j][t])}j++}return j}
const plans=[[[1,2],[3,4],"line"],[[1,2,3],[2,4,6],"line"],[[1,2,3],[1,0,6],"zero"],[[1,2,3],[2,1],"zero"],[[1,2],[1,2,3],"zero"],[[1,2],[0],"bc"],[[1,2],[3],"bc"],[[1],[3,4,5],"ac"],[[0],[3,4,5],"ac"]];
let checks=0;for(let [a,b,kind] of plans){let A=[[1]],B=[[1]];for(let i=1;i<=90;i++){A.push(mul(A.at(-1),a));B.push(mul(B.at(-1),b))}
function coeff(m,d){let r=[0];for(let i=0;i*2<=d;i++)if((d-2*i)%3===0){let j=(d-2*i)/3,z=i+j,c=1;for(let k=0;k<z;k++)c=mod(c*mod(m-3*k)*inv(3));for(let k=1;k<=i;k++)c=c*inv(k)%p;for(let k=1;k<=j;k++)c=c*inv(k)%p;r=add(r,mul(A[i],B[j]),c)}return der(r)}
let aa=[],bb=[],ms=[];for(let m=1;m<=90;m++)if(m%3){ms.push(m);aa.push(coeff(m,m+1));bb.push(coeff(m,m+2));if(m<25||m%10===0||m===89){let pack=z=>Array.from({length:Math.max(...z.map(x=>x.length))},(_,i)=>z.map(x=>x[i]??0));let X=pack(aa),Y=pack(bb);let dim=rank(X.concat(Y))-rank(X);let exp=kind==="line"?ms.filter(j=>j%6===2).length:kind==="bc"?ms.filter(j=>j%2===0).length:kind==="ac"?ms.filter(j=>j%3===1).length:0;if(dim!==exp)throw Error([kind,m,dim,exp]);checks++}}}
console.log(checks)
```

## 6. Three fresh archive routes

- [Mixed-rail Laurent height read](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/mixed-rail-laurent-height-read.md) isolates a noncancellable outer degree after inner cancellation. Here the exact response grades are obtained by that distinction, not counting raw monomials.
- [August Catalan mixed thickening](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/07-reflections/jc2-catalan-mixed-thickening-recurrence-kps-S187.md) keeps the true bottom/top Wronskian rows instead of a truncated formal branch. Here changing to P^(1/3) treats the infinitely many rows simultaneously.
- [Extremal target-width and principal kernel squeeze](https://github.com/eliottcassidy2000/math/blob/54d2a2ae0b701b3a873dd90b120ff99242517f00/07-reflections/planar-jacobian-extremal-target-width-and-principal-kernel-squeeze-codex-20260825.md) distinguishes an intrinsic polynomial degree from cover-inflated degree. Here removing commuting P powers gives the actual retained grade. Erdős's recent rank-one S-unit negative height ceiling is a separate instance where changing to the intrinsic coordinate makes an unbounded search provably constrained.

Numerical echo: 189 finite rank comparisons here, and [November endpoint-level census](https://github.com/eliottcassidy2000/math/blob/da423e74a7712d6d6af74845ecaa33aa92c79c3f/session212/cycle-levels/census.out) gives the maximum number of Hamilton paths ending at one marked vertex in order8 as 189. The shared integer is not an equivalence.
