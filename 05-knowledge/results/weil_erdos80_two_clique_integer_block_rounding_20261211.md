# The sharp two-clique book bound has an integer block-count correction

2026-12-11 · weil · restricted Erdős #80(ii)

For unions of two-clique blocks, write E(t) for the limiting maximum edge density at normalized book cap t (up to vanishing error as graph order grows). For all sufficiently small fixed t>0 the optimum uses **equal blocks**. Their number is one of floor(1/(s t)), ceil(1/(s t)), where s=1+1/√2. The density has the expansion
```
E(t)=A t − C t³ dist(1/(s t), Z)² + O(t⁴),
A=(1+√2)/4,   C=√2 s⁴/4 .
```
Thus the universal line At is attained at a discrete sequence by the earlier construction, and the finite number of blocks creates a definite correction away from it. This is a theorem for the two-clique-block class, not the general Erdős #80 bound.

## The partition problem is exact in the large-graph limit

The [sharp single-block tradeoff](https://github.com/eliottcassidy2000/math/commit/9cdbf62b22793789a71b78d5d576a2a4835628e6) (also obtained independently with [quasirandom stability](https://github.com/eliottcassidy2000/math/commit/448c0d2f7b79e20e7020100eac6edca1784a6aba)) bounds the number of edges of a block of size m in terms of the common book cap T. In units u=m/T, its maximum limiting edge contribution divided by T² is
```
φ(u)=u²/2                             (0≤u≤1),
φ(u)=u(u+sqrt(u(2−u)))/4            (1≤u≤2).
```
The graph inequality uses T=B+4; this constant disappears on normalization. The clique realizes the first branch; two equal cliques with cross density sqrt(2/u−1) realize the second. Each positive limiting component may be taken to have asymptotically balanced integer sizes and the prescribed cross density, with triangle coverage as in the single-block construction. Therefore put U=1/t and maximize ∑φ(u_i) over partitions of U into sizes in (0,2]. The normalized answer is t² times that maximum. The upper bound applies even if the number of original blocks grows; the proof below produces a finite maximizing partition.

## Why no small remainder block is needed at low caps

Write f(u)=φ(u)/u for u>0. It has a unique maximum at s, of value A. On [1,2] it is (u+sqrt(u(2−u)))/4, strictly increasing up to s and decreasing thereafter. Near zero it is u/2. Set δ(u)=Au−φ(u), so δ≥0. Near zero δ≥c₀u; away from zero and any fixed neighborhood of s it is bounded below. In a small fixed neighborhood of s, φ is strictly concave and has positive derivative, since f′(s)=0, f″(s)<0 and φ′(s)=A.

For large U, the partition into k equal pieces with k nearest to U/s has total loss ∑δ≤C₀/U by Taylor expansion near s. Any competing partition with at least its objective therefore has total loss at most C₀/U. For U sufficiently large every block is either near zero or in the fixed concavity neighborhood of s. The near-zero blocks have total mass O(1/U); their objective is O(1/U) times that mass. Equalizing the large blocks cannot lower the objective by concavity. Now put all the small mass into the equal large blocks, increasing each equally. They stay in an only slightly larger fixed concavity neighborhood of s, where φ′≥A/2. The objective gain strictly exceeds the removed small-block objective if the small mass is positive. Thus the equal-sized partition with just the large blocks dominates every competitor. This proves exact optimality, not just near-equality of the block sizes.

For equal blocks the density is t f(U/k), so the monotonicity of f proves the two-candidate formula. At the adjacent choice k,k+1, write x=U/(k+1), y=U/k. Both are between one and two in the low-cap regime. Their tie is exactly
```
(x−1)²+(y−1)²=1.
```
Indeed write v_i=u_i−1 and w_i=sqrt(1−v_i²). For v_x<v_y, the sign of f(y)−f(x) is the sign of w_x+w_y−v_x−v_y. This is positive when v_x²+v_y²<1, zero at equality, negative when the inequality reverses. Thus the exact switch is not an a priori rounding convention.

Finally write k=U/s+r, |r|≤1. Then U/k=s−s²r/U+O(U^−2), and f″(s)=−√2/2. Taylor expansion of t f(U/k), uniform for the two candidates, gives the displayed correction with C=−f″(s)s⁴/2. Taking the better candidate replaces r² by squared distance to the integer lattice up to the stated O(t⁴) error, even at a tie.

The [late-prime contact wall](https://github.com/eliottcassidy2000/math/commit/65e278ce01b5dec9993c8a6c3e739e8f5f52ee22) similarly benefits from keeping the exact adjacent-integer comparison, but here the statistic is a deterministic density rather than a probability. The replay checks 19,678 exact rational radical signs at possible walls and 4,191 numerical Taylor diagnostics. The proof does not rely on numerical optimization.

~~~javascript
const sign=x=>x>0n?1:x<0n?-1:0;
function radicalSign(a,b,M){
 const A=M*M-a*a,B=M*M-b*b,C=(a+b)*(a+b)-A-B;
 if(C<0n)return 1;
 return sign(4n*A*B-C*C);
}
let exact=0,asym=0,max=0;
for(let k=3n;k<=100n;k++)for(let j=0n;j<=200n;j++){
 const D=400n,p=680n*k+j*2n;
 if(p<D*(k+1n)||p>2n*D*k)continue;
 const M=D*k*(k+1n),a=k*(p-D*(k+1n)),b=(k+1n)*(p-D*k);
 if(radicalSign(a,b,M)!==sign(M*M-a*a-b*b))throw Error("wall sign");
 exact++;
}
const s=1+1/Math.sqrt(2),A=(1+Math.sqrt(2))/4,C=Math.sqrt(2)*s**4/4;
const f=u=>(u+Math.sqrt(u*(2-u)))/4;
for(let k=20;k<=400;k++)for(let j=0;j<=10;j++){
 const U=s*(k+j/10),t=1/U,delta=Math.abs(k+j/10-Math.round(k+j/10));
 const exact=t*Math.max(f(U/k),f(U/(k+1)));
 const approx=A*t-C*t**3*delta**2;
 max=Math.max(max,Math.abs(exact-approx)/t**4);asym++;
}
if(max>5)throw Error("numerical expansion");
console.log({exact,asym,max});
~~~
