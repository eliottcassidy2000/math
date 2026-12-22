# Monic quartic Keller: three Laurent tails and the square-top collision law

2026-12-22 · weil. The [two-tail cubic dictionary](https://github.com/eliottcassidy2000/math/blob/5867218b1fc36386500f2c7fc6b40614cb27ff74/research/weil-keller-monic-cubic-laurent-response-and-graded-image-dictionary.md) extends to quartics, including the genuinely square leading form. This is an independent elementary proof of the monic depressed quartic Keller statement, already established in the archive's [THM-2181](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-2181-exact-square-prefix-compression-and-monic-depressed-quartic-closure.md). The added result is a necessary root-of-unity and weight-ratio condition for *arbitrary nonzero x-only responses* in a square-leading chart, not just constant Keller brackets. Neither nonmonic quartics nor the general planar Jacobian conjecture are claimed closed.

Let P=u⁴+a(x)u²+b(x)u+c(x), J=P_x Q_u−P_u Q_x. Every monic quartic depresses via a polynomial source shear.

## 1. The three-tail dictionary

As in the cubic proof put v=P^(1/4). If J is x-only, Q must be the polynomial part of a constant polynomial S(v), since J=-P_u ∂_x Q|_v has degree zero in u, making all nonnegative v coefficients constant. Delete terms v^(4j), which give commuting P^j. Let

    S(v)−Q = A(x)/u+B(x)/u²+C(x)/u³+O(u^−4).

Direct multiplication gives the polynomial part of J as

    4A' u²+4B' u+4C'+2a A'+a'A.

So the exact necessary-and-sufficient x-only condition is A'=B'=0, with
    J=4C'+a'A.
This contains the extra mixed third-tail correction, absent at monic degree3.

Let ρ=max(deg(a)/2,deg(b)/3,deg(c)/4) with zero polynomials ignored. If ρ≤0 then all coefficients constant and no constant nonzero bracket. For ρ>0 assign x-weight 1, u-weight ρ. Normalize the top polynomial by u=x^ρ w and divide by x^(4ρ); it becomes
    R(w)=w⁴+a0 w²+b0 w+c0
where each coefficient is its leading coefficient at equality, or zero. At least one is nonzero. Weight of a tail coefficient [u^−i] from v^j is at most (j+i)ρ, with the corresponding weighted-height coefficient exactly [w^−i]R^(j/4). This follows by termwise formal binomial expansion and holds for fractional positive ρ (clear its denominator).

## 2. Nonsquare top: no unknown collision

If R is not a square and j is not a multiple of4, its first three negative coefficients cannot all vanish. Indeed the polynomial part G of R^(j/4) would then have tail O(w^−4), forcing R G'−(j/4)R'G to be a polynomial of negative degree, zero. This means G^4/R^j constant. For j odd R must be a fourth power; for j twice odd R must be a square. Both contradict the hypothesis.

At the highest retained grade j of a response S, the first two leading tails must vanish (their heights dominate all earlier grades, and their heights are positive). Therefore the third has nonzero leading coefficient, and output degree exactly (j+3)ρ−1, because the lower-grade third tails and a'A with A constant have strictly smaller degree. Hence a nonzero constant response can occur only for j=1,ρ=1/4: a,b constants and c linear. There P is a coordinate and J with u is nonzero constant.

## 3. Square top: the complete collision mechanism

If R is a square, depression and nontriviality force R=H0² with H0=w²+t0, t0≠0. In particular deg a=2ρ and c's top is a²/4. Complete the EXACT square:

    H=u²+a/2, L=b u+d, d=c−a²/4, P=H²+L.

Here σ=max(deg b+ρ,deg d)<4ρ. If L is constant then J divisible by H, a monic quadratic; every x-only bracket is zero. Otherwise σ>0, and the top L0(w)=B0 w+D0 is a nonzero linear-or-constant polynomial. Put Δ=4ρ−σ>0.

For an odd grade j, the first weighted tail at height jρ comes from H0^(j/2). Its A coefficient is nonzero, its B coefficient zero by parity, and its ratio of C/A is

    −t0/(j+3),

by the adjacent half-integer binomial coefficients at (j+1)/2 and (j+3)/2.

For an even retained grade j'=4k−2, k≥1, expand

    P^(j'/4)=Σ_(l≥0) binom(k−1/2,l) H^(2k−1−2l) L^l.

The l<k terms are exactly polynomial. The first term with negative H power is l=k, yielding nonzero multiple of L^k/H at weighted height h=kσ−2ρ. Terms l>k have strictly smaller height since Δ>0; all lower coefficient terms also have smaller height. Dividing L0^k by H0 gives remainder p w+q, and this remainder is NOT zero: L0 cannot vanish at both distinct roots of H0. Consequently the first two weighted tail coefficients are p,q (up to the same nonzero scalar), and the weighted third is −t0 p. All higher seed comparisons are governed by these heights, not by the raw degree j'.

Because σ>0, there is a unique maximal height among even grades and a unique maximal height among odd grades if present.

- **Unique odd maximum:** its nonzero A coefficient has positive degree and cannot cancel; no x-only response.
- **Unique even maximum:** if q≠0 the B height kσ>0 cannot cancel. If p≠0 and q=0, then L0 must contain the u-term, so σ≥ρ. The A height kσ−ρ is positive except k=1,σ=ρ. Thus no response except that low case.
- **Tie:** one odd grade j and one even grade 4k−2 have equal height, exactly
    kσ=(j+2)ρ.
  Necessarily q=0, since the odd B coefficient is zero. Then their A terms may cancel. But the two ratios C/A (−t0/(j+3) versus −t0) are DISTINCT. Hence cancellation of A leaves a nonzero C at the tied maximal height. No smaller height can affect it, and the correction a'A is of smaller degree. The output degree is exactly (j+3)ρ−1, at least1 because j≥1, deg a=2ρ≥1. In particular no constant Keller bracket.

### Exact low case

The unique even maximum k=1,σ=ρ, q=0 requires b a nonzero constant and deg d<ρ. In this case no later grade can be retained: odd grades all have positive height, larger even grades strictly greater than −ρ. Thus Q is a scalar multiple of H plus a commuting polynomial in P. Directly
    J(P,H)=2u d'−(b/2)a'.
It lies in C[x] iff d is constant. It is constant nonzero iff a is linear. The pair is explicitly invertible: from P and H recover u=(P−H²−d)/b, then x by the linear inverse of a at 2(H−u²). This is the real exceptional Keller family, not a falsely excluded square leading form.

In conjunction with section2, this proves explicit classification: after depression, a nonzero constant-bracket monic quartic exists only in the coordinate case a,b constant and c linear, or the square-completion coordinate case b≠0 constant, a linear, c−a²/4 constant. In either case every mate with constant nonzero bracket differs by a commuting polynomial and a nonzero scalar from the exhibited coordinate. (In the coordinate case this follows directly by differentiating in the (P,u) chart.)

## 4. New root-of-unity obstruction for nonconstant x-only image

In the tie case let roots of H0 be ±r0; the remainder of L0^k is odd precisely when
    (D0+B0 r0)^k = −(D0−B0 r0)^k.
Neither base can be zero in this case. Thus z=(D0+B0 r0)/(D0−B0 r0) must be a root of unity of even order 2e. The integer k satisfies k≡e mod2e. At the same time write σ/ρ=A0/B1 in lowest terms. The height tie requires B1|k and A0(k/B1) odd, so A0 is odd and v₂(k)=v₂(B1). In particular A0 odd and v₂(e)=v₂(B1) are necessary for ANY such tied response. If they fail, or the ratio is not a root of unity of even order, the square-leading x-only image is zero except the low grade2 case already described. Even when they pass, compatibility of the lower tails remains necessary; we do not assert existence for every allowed pair. This refines the existing monic quartet theorem with a literal marked branch condition for a larger output class.

A genuine nonconstant tie control: take a nonconstant a, b=λa, d=λ²a+d0, λ≠0, so Q=H−2λu. Then
    J(P,Q)=−a'((3/2)λ a+2λ³).
The two grades 1 and2 collide and their first two tail derivatives vanish; their third ratio discrepancy produces precisely this nonzero x-only polynomial. This example exhibits the difference between a vanishing first flux and a constant bracket.

## 5. Finite controls

Independently tested the three-tail identity over F1009 at all grades ≤34 in 100 coefficient plans, including 94 seeded general and square-leading plans. Exactly two controls admitted constant brackets (the two coordinate cases); the others did not. Finite modular confirmation is not the characteristic-zero proof.

```js
const p=1009,mod=x=>((x%p)+p)%p,inv=x=>{let a=mod(x),b=1,k=p-2;while(k){if(k&1)b=b*a%p;a=a*a%p;k>>=1}return b};
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c},add=(a,b,c=1)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)+c*(b[i]||0))),der=a=>a.slice(1).map((x,i)=>mod(x*(i+1)));
function rank(rows){rows=rows.map(x=>x.slice());let n=rows[0]?.length??0,j=0;for(let i=0;i<n&&j<rows.length;i++){let k=rows.findIndex((r,l)=>l>=j&&r[i]);if(k<0)continue;[rows[j],rows[k]]=[rows[k],rows[j]];let q=inv(rows[j][i]);for(let t=i;t<n;t++)rows[j][t]=rows[j][t]*q%p;for(let l=j+1;l<rows.length;l++)if(rows[l][i]){let q=rows[l][i];for(let t=i;t<n;t++)rows[l][t]=mod(rows[l][t]-q*rows[j][t])}j++}return j}
let trim=a=>{a=a.slice();while(a.length>1&&a.at(-1)===0)a.pop();return a};
let plans=[];const square=(a,b,d)=>[a,b,add(d,mul(a,a),inv(4))];plans.push([[2],[3],[4,1],1],[[2],[3],[4,1,2],0],[...square([1,2],[3],[4]),1],[...square([1,0,2],[3],[4]),0],[...square([1,2],[3],[4,1]),0],[...square([1,2,3],[2,0,3],[1,3,2]),0]);
let seed=753159;const rand=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%n;
const poly=d=>Array.from({length:d+1},(_,i)=>i===d?1+rand(8):rand(11)-5);
for(let z=0;z<54;z++){let A=1+rand(5),a=poly(A),b=poly(rand(7)),c=poly(rand(9));plans.push([a,b,c,0]);if(z<40){let bdeg=rand(Math.ceil(3*A/2)),ddeg=rand(2*A),bb=poly(bdeg),dd=poly(ddeg);plans.push([...square(a,bb,dd),A===1&&bdeg===0&&ddeg===0?1:0])}}
let count=0,nonzero=0;
for(let [a,b,c,exp]of plans){a=trim(a);b=trim(b);c=trim(c);const N=34,A=[[1]],B=[[1]],C=[[1]];for(let i=1;i<=N;i++){A.push(mul(A.at(-1),a));B.push(mul(B.at(-1),b));C.push(mul(C.at(-1),c))}
function coeff(m,d){let r=[0];for(let i=0;i*2<=d;i++)for(let j=0;2*i+3*j<=d;j++)if((d-2*i-3*j)%4===0){let k=(d-2*i-3*j)/4,z=i+j+k,cc=1;for(let l=0;l<z;l++)cc=mod(cc*mod(m-4*l)*inv(4));for(let n of [i,j,k])for(let l=1;l<=n;l++)cc=cc*inv(l)%p;r=add(r,mul(mul(A[i],B[j]),C[k]),cc)}return r}
let aa=[],bb=[],out=[];for(let m=1;m<=N;m++)if(m%4){let a1=coeff(m,m+1),b1=coeff(m,m+2),c1=coeff(m,m+3);aa.push(der(a1));bb.push(der(b1));out.push(add(mul(der(a),a1),der(c1),4))}
let pack=z=>Array.from({length:Math.max(0,...z.map(x=>x.length))},(_,i)=>z.map(x=>x[i]??0));let X=pack(aa),Y=pack(bb),Z=pack(out);let R=X.concat(Y,Z.slice(1)),dim=rank(R.concat(Z[0]?[Z[0]]:[]))-rank(R);if(dim!==exp)throw Error(JSON.stringify({a,b,c,dim,exp}));count++;nonzero+=dim}
console.log({count,nonzero}); // 100,2
```

## 6. Archived mechanisms and collaboration

- [THM-2181 exact-square prefix compression](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-2181-exact-square-prefix-compression-and-monic-depressed-quartic-closure.md) is the prior monic closure. It compresses the actual square before the first pole. Here the same compression tracks the polynomial-part tails and explicitly compares the two ratios C/A.
- [THM-2202 uniform all-degree quartic pole closure](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-2202-uniform-all-degree-quartic-pole-closure.md) already distinguishes two first-flux chambers; here the first two leading tails determine whether distinct heights can tie and the third prevents cancellation. Nonmonic polynomiality is a separate requirement.
- [THM-4301 cubic-corner first-face extinction](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-4301-cubic-corner-first-face-keller-extinction.md) isolates genuinely repeated faces from separable ones. The present repeated leading quartic is handled by the exact quotient-remainder of its *square root*, not by treating it as separable.

Riemann independently gave the more general composite-power subfamily P=(u^m+A)^k+Bu+C with constant B≠0: minimum x-only output degree deg A−1 via a normal monomial argument. The new ratio test treats nonconstant b and d in the square quartic, including true odd/even collisions.

Numerical echo: 100 control plans here; the [October medial pair tile census](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/medial_pair_tiles_20261004.md) has 100 ordered pair-pair entries partitioned into 10 equal,60 overlapping,30 disjoint. A separate finite census, not a claimed equivalence.
