# Exact symmetric Boolean-cube approximation in every degree and characteristic

Let K be any field, n,D nonnegative integers with 1≤D≤n, and let sigma_D(x)=sum_{|S|=D} prod_{i∈S} x_i on the Boolean cube {0,1}^n. This equals the integer binomial(namely binom(|x|,D)) evaluated in K. We determine its exact distance from ALL polynomials of degree <D, not merely symmetric ones. The formula also works when D is not a power of the characteristic.

Set m=floor((n−D)/2), c=m+1. Then the exact optimum number of mismatches is
    E_K(n,D)=sum_{w=0}^n binom(n,w) 1[binom(w−c,D)≠0 in K],
where the binomial at negative integer arguments is the generalized integer binomial. An optimal approximation is the symmetric polynomial
    P(x)=sigma_D(x)−binom(|x|−c,D).

Proof: work in the algebra of K-valued functions on the cube with squarefree monomial basis. Multiplication by sigma_D−P is diagonal in the point basis, so its rank is its number of nonzeros. Its leading blocks with degree increase precisely D are the incidence matrices W_(j,j+D) of j-subsets contained in (j+D)-subsets, independent of the lower-degree polynomial P. Selecting invertible submatrices in those blocks gives a block triangular minor with nonzero diagonal, so the rank is at least the sum of their ranks. This argument works for any field.

By Wilson's diagonal form for inclusion matrices (European J. Combin. 11, 1990, 609–615; [primary source](https://www.sciencedirect.com/science/article/pii/S0195669813800467/pdf)), when j≤m, the rank is the sum of binom(n,i)−binom(n,i−1) over i=0..j for which binom(j+D−i,D) is nonzero in K. In characteristic zero all the indicators are one. Put t=j−i and sum over j≤m; the difference of binomial coefficients telescopes, giving
    sum_{j≤m} rank W_(j,j+D)
      = sum_{t≥0: binom(D+t,D)≠0} binom(n,m−t).
For j>m, complementing sets transposes the inclusion matrix and gives similarly
    sum_{t≥0: binom(D+t,D)≠0} binom(n,m+D+1+t).
Both sums are finite by the convention binom(n,w)=0 outside [0,n].

Now generalized Vandermonde says binom(w−c,D)=sum_{i=0}^D binom(−c,D−i) binom(w,i), so its top degree term is sigma_D; their difference is a valid lower-degree polynomial. The residual binomial vanishes on the central D weights c,...,c+D−1. On the right of that band it is binom(D+t,D); on the left it is binom(−1−t,D)=(-1)^D binom(D+t,D). Therefore its support is exactly the two telescoped sums. This proves equality, not a bound. The argument is entirely integral except for reading the field's zero coefficients. If D>n the target is identically zero, with zero error.

In characteristic p, Lucas describes the support by the digitwise condition on w−c modulo M=p^L>D: if D=∑ D_j p^j, every digit of w−c must be at least D_j. In the special case D=p^k this is one out-of-reach digit and exactly p−1 of the p alternating stripe classes are errors (with a central white stripe). At general D the errors form a nested digit board rather than a single alternating stripe. For fixed p,D and n→∞, the optimal error fraction converges to
    ∏_{j=0}^{L−1}(p−D_j)/p.
Indeed each weight residue modulo M becomes uniform, with Fourier deviations bounded by M cos^n(pi/M); the digit restriction has exactly ∏(p−D_j) residues. In characteristic zero the exact error is everything outside the central D weights. Thus the theorem is an all-degree, all-characteristic extension of the single binary-digit rank calculation.

## Weighted carries and the exact 3→5 transition

For integer L(x)=c0+∑c_i x_i, let f(x)=binom(L(x),D) read in K of characteristic p. The generating polynomial ∏[1+x_i((1+z)^c_i−1)] times (1+z)^c0 (formal series if some exponents are negative) shows that the top degree D part is
    ∑_{|S|=D} (∏_{i∈S} c_i)x^S.
The number of active coordinates is m0=#{i:p∤c_i}. For any coefficient bank, the same leading-block bound on those coordinates holds: the weighted inclusion matrix is a diagonal rescaling of the unweighted one, since its entry at S⊂T is ∏_{i∈T\S} c_i. Condition on inactive coordinates (they affect only lower-degree terms). The exact unweighted lower bound E_K(m0,D) times 2^(n−m0) follows.

If all nonzero residues c_i are in one antipodal pair {u,−u}, complement the variables of sign −u. The degree-D part now equals u^D sigma_D on the active coordinates, and all differences introduced have lower degree. Hence the bound is attained exactly by the preceding construction after scaling and recomplementing. In particular this handles ALL integer weight banks in characteristics 2 AND 3, for every D, since every nonzero coefficient in those fields lies in one antipodal pair. If m0<D the degree-D part vanishes and exact agreement is possible.

At p=5 an additional magnitude class appears and actual disagreement may be larger than the leading-rank bound. For n=2,D=1, weights (1,2) give four distinct outputs and nearest constant differs on three points, versus only two for unit weights. More substantially n=4,D=2, weights (1,1,2,2) give the quadratic leading part whose distance from all affine polynomials over F5 is 8 (of 16), whereas the unweighted optimum is 6. Exhausting all 5^5 affine coefficient lists gives the integer certificate below. This is a real 3→5 obstruction from additional unit orientations, not merely a shared number.

```js
let p=5,cs=[1,1,2,2],F=[];
for(let x=0;x<16;x++){let s=0;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if((x>>i&1)&&(x>>j&1))s+=cs[i]*cs[j];
 F.push(s%p)}
let best=16;
for(let code=0;code<p**5;code++){let t=code,a=[];for(let i=0;i<5;i++){a.push(t%p);t=Math.floor(t/p)}
 let err=0;for(let x=0;x<16;x++){let s=a[0];for(let i=0;i<4;i++)if(x>>i&1)s+=a[i+1];if(s%p!==F[x])err++}
 best=Math.min(best,err)}
if(best!==8)throw Error("weighted defect");
```

The exact all-degree result can price polynomial preservation of a named residue-weight function separately from any other phases or Boolean statistics. It is a mathematical statement about Hamming-weight functions and incidence rank; no cryptanalytic application or security estimate is proposed.

Archive transfer: prime-rung digit tricks use the same generalized binomial staircase, and the six-context tournament mark now has a precise distinction between a leading homogeneous coefficient and physical support. The dyadic Ferrers carry board preserves the sign/opposite orientation; at primes above 3 it must remember which magnitude class as well. Wilson's diagonal form is the integral bridge, not an analogy by coincident numbers.
