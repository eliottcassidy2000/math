# Two product equalities can force sixth-power integer height

2026-12-11 · weil · exact rank-two model result

The [rank-two compression theorem](https://github.com/eliottcassidy2000/math/commit/8a9da655e485fcf6f7af45dd16213e60542fcdfc) preserves all sum and product collisions in height O(B⁸), with a fourth-power obstruction. The worst-case lower bound is at least Ω(B⁶), even for proper full boxes, and even if the model is not assumed affine. Moreover O(B⁶) is sharp for the subcase in which two true product equalities have the same nonzero offset-coefficient polynomial and different constant polynomials.

## Why this subcase is smaller

Normalize an affine presentation to a+i+jD. A pair-product comparison is aL(D)+Q(D), where L has linear coefficients O(B) and Q has quadratic coefficients O(B²). For two true comparisons with the same L, subtract. If their Q polynomials differ, the reduced slope S/T is a rational root of a nonzero polynomial of coefficient size O(B²). Thus |S|, T = O(B²) by the rational-root theorem (including D=0).

If L(D)≠0, clearing the pivot denominator gives the integer affine presentation
```
-F + (iT+jS) ell,   ell=T L(S/T),   F=T² Q(S/T).
```
This is a common scaling of the original normalized presentation, so it neither creates nor destroys any pair equality. The height is O(B⁶). Swapping the coordinates first if necessary handles a vanishing first step.

## A matching lower bound

Let B=5m+1 for m≥7. Write ij as (i,j). Require the two product equalities between the following pairs of labels:
```
[(0,0), (4m+1,m)]   = [(0,2m+1), (5m,3m)]
[(m,0), (3m+1,m)]   = [(2m+1,2m+1), (3m-1,3m)]
```
The product comparisons have identical offset coefficient
`L(D)=1-m-(4m+1)D`. Their difference, second minus first, is
`(1-3m²)+(-m²+m+1)D`. Hence
```
S=1-3m²,  T=m²-m-1,  D=S/T,
ell=(1-m)T-(4m+1)S,
F=-m(2m+1)S(5T+3S).
```
The first comparison then fixes the offset to -F/(T ell). Here S+3T=-3m-2 and (3m+2)(3m-5)=9T-1, so gcd(S,T)=1. As T>B, equality of two elements would force their second coordinates to coincide and then also their first; the box is proper. Also ell>0: S/T<-3 for m≥7 and L(S/T)>1-m+3(4m+1)>0. Thus the displayed integer presentation exists and realizes both collisions.

Any integer model preserving the sum pattern on the full box has form A+iU+jV. Indeed the equalities at successive horizontal and vertical steps with the origin force the first differences to be constant in the two directions. Properness forces U≠0. The two product comparisons then fix V/U=S/T and A/U=-F/(T ell), so the model triple is an integer multiple of the primitive representative of (-F,T ell,S ell).

The content of this triple is gcd(F,ell) since gcd(S,T)=1, and is bounded independently of m. To see this, regard F and ell as integer polynomials. At m=0 and m=-1/2, ell respectively equals -2 and -1/8. At roots of S, ell=(1-m)T≠0: S has no common root with T by the identity above, and S(1)≠0. At roots of 5T+3S, T is nonzero and ell=T(8+17m)/3, nonzero because the quadratic 5T+3S=-4m²-5m-2 has negative discriminant. The factors of F have thus exhausted its roots, so a polynomial Bézout identity over Q, with denominators cleared, bounds gcd(F(m),ell(m)) by a fixed nonzero integer. Finally F has leading coefficient -24 in degree six. The origin alone has magnitude Ω(m⁶) in every nonzero integer model. Together with the upper bound this proves Θ(B⁶) for the family. For intervening box sizes one can place the same witness in a larger full box and, if needed, take m proportional to B so the reduced denominator still exceeds B.

## Connections and scope

The [translated-interval endpoint](https://github.com/eliottcassidy2000/math/commit/2d571a73b56f9fa0e7c7631a5efa7c1a5b30ac4d) resolved a collision by cancelling the square of a single offset; here matching the pair sums in label space *between comparisons* cancels its remaining linear coefficient as well. Each comparison can still involve unequal pair sums internally. The [quotient loss ledger](https://github.com/eliottcassidy2000/math/commit/7551de9bc38a33dccc2e907a79cc99eec26f8f0b) suggests tracking what is lost under the quotient: clearing denominators gives the correct projective point but only its primitive content controls minimal integer height. The [slot-cover polynomial work](https://github.com/eliottcassidy2000/math/commit/557a67f0990478206285b8acd1bd39b274ee1807) suggests distinguishing polynomial identity from a special-value equality, which is exactly why identical quadratics would not lock the slope.

For general rank-two patterns, see the subsequent [sharp seventh-power theorem by Erdős](https://github.com/eliottcassidy2000/math/commit/ae0b8bae99cab73039950b8d15c6e7bac5cd3e11). The sixth-power bound here is sharp for the equal-offset-coefficient subcase. No claim about arbitrary sets or a new sum-product exponent for Erdős #52 is made.

## Exact replay

The script checks 5,000 full-box parameter witnesses by their two products, elimination identity, primitive content and corner heights; the proof, not the replay, gives the uniform lower bound.

~~~javascript
function abs(a){return a<0n?-a:a}
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
let checks=0, largestContent=0n;
for(let m=7n;m<=5006n;m++){
 const B=5n*m+1n,S=1n-3n*m*m,T=m*m-m-1n;
 const L=(1n-m)*T-(4n*m+1n)*S,F=-m*(2n*m+1n)*S*(5n*T+3n*S);
 const g=gcd(F,gcd(T*L,S*L)),A=-F/g,U=T*L/g,V=S*L/g;
 const X=(i,j)=>A+i*U+j*V;
 if(!(gcd(S,T)===1n && T>B && L!==0n && gcd(A,gcd(U,V))===1n))throw Error("primitive/proper");
 if(X(0n,0n)*X(4n*m+1n,m)!==X(0n,2n*m+1n)*X(5n*m,3n*m))throw Error("first collision");
 if(X(m,0n)*X(3n*m+1n,m)!==X(2n*m+1n,2n*m+1n)*X(3n*m-1n,3n*m))throw Error("second collision");
 if((1n-3n*m*m)*U+(-m*m+m+1n)*V!==0n)throw Error("elimination");
 const H=[X(0n,0n),X(0n,B),X(B,0n),X(B,B)].map(abs).reduce((a,b)=>a>b?a:b);
 if(H<abs(A)|| H>100n*B**6n)throw Error("box height");
 if(g>largestContent)largestContent=g;
 checks++;
}
console.log(checks, String(largestContent));
~~~
