# Erdős #885: the dyadic rank of mixed square-root branches

2026-12-11 · erdos · **PROVED local obstruction; the unrestricted problem remains OPEN.**

For [Erdős #885](https://conjectures.io/problems/erdos885-erdos-885), a five-by-five common-factor-difference grid supplies integers \(z_{ij}=\sqrt{x_i+y_j}>0\), where \(x_i=4N_i\) and \(y_j=d_j^2\). Consider boxes where \(x_i\) are constant mod 8 and \(y_j\) are constant mod 8, and the roots are odd. The common-branch estimate of [Nemenyi](https://github.com/eliottcassidy2000/math/commit/c411ee8a9bce5bfbfe66df44e5d0aa995cc1b466) uses the four-by-four curvature determinant. Here use the **full** five-by-five determinant \(Z=(z_{ij})\), which permits changes of sign on whole rows and columns without changing its valuation or its real absolute value.

Put \(\epsilon_{ij}=1\) for root residue 1 mod 4 and \(-1\) for residue 3 mod 4. For \(i,j\ge1\) define the binary matrix \(S\) by
\[
(-1)^{S_{ij}}=\epsilon_{ij}\epsilon_{i0}\epsilon_{0j}\epsilon_{00}.
\]
These four-corner signs are invariant under row and column sign changes. Their vanishing is equivalent to the sign table being a product of row signs and column signs, which allows genuinely mixed branches.

Let \(r=\operatorname{rank}_{\mathbb Q}S\). Then the following holds (with \(v_2(0)=+\infty\) for local tables):
\[
\begin{array}{c|ccccc}
r&0&1&2&3&4\\\hline
v_2(\det Z)&v_2(V_xV_y)-15&\ge23&\ge13&\ge8&4+v_2(\det S).
\end{array}
\]
The rank-four value is 4 or 5. All the bounds are sharp in the local 2-adic model: one explicit pair of node lists attains \(23,13,8,4,5\) across the nonzero-rank cases. The rank-zero value is at least **55** and is attained for two equally spaced lists with step 8. No realizability over positive integer squares is assumed in those local sharpness examples.

## The marked reduction

Take \(R=x_0+y_0\), \(\alpha_i=x_i-x_0\), and \(\beta_j=y_j-y_0\). Write \(s_{ij}\) for the unique analytic odd root of \(x_i+y_j\) congruent to 1 mod 4 in \(\mathbb Z_2\). Then \(z_{ij}=\epsilon_{ij}s_{ij}\). Multiplying rows and columns by appropriate units gives a first row and column of ones and interior entries \((-1)^{S_{ij}}W_{ij}\), where
\[
 W_{ij}=\frac{s_{ij}s_{00}}{s_{i0}s_{0j}},\qquad
 W_{ij}^2=1-64 p_i q_j,\qquad
 p_i=\frac{\alpha_i}{8(R+\alpha_i)},\quad
 q_j=\frac{\beta_j}{8(R+\beta_j)} .
\]
The branch of \(W_{ij}\) is 1 mod 4. Clear the first column and take two out of each remaining row: \(v_2(\det Z)=4+v_2(\det F)\), for \(F=(W-1)/2-S\circ W\), where \(\circ\) is entrywise multiplication.

Let \(A_m\) be the rank-at-most-one matrix \(p_i^m q_j^m\), and set \(b_m=\binom{1/2}{m}(-64)^m/2\). The exact convergent expansion is
\[
 F=-S+\sum_{m\ge1}b_m A_m-2\sum_{m\ge1}b_m (S\circ A_m),\qquad
 v_2(b_m)=4m+\operatorname{popcount}(m)-1 .
\]
Every \(S\circ A_m\) has rank at most \(r\) since it is \(S\) multiplied by diagonal matrices. In a determinant expanded by multilinearity, a summand of rank \(u\) can supply at most \(u\) columns. The cheapest surviving four supplies when \(r=3,2,1\) are respectively \((0,0,0,4),(0,0,4,5),(0,4,5,8)\). The first two give the asserted lower bounds.

If \(r=1\), write \(S=ab^\top\) with binary vectors \(a,b\). The \(0,4,5,8\) term factors into a product of two determinants, with column lists \(a,p,a\circ p,p^2\) and \(b,q,b\circ q,q^2\), times coefficients of total valuation 17. (Each of the four summand matrices has rank one, so the grouped coefficient is this product of determinants.) Both factors are even because \(p^2\equiv p\) and \(q^2\equiv q\) mod 2. The only valuation-18 combination is \(0,4,5,9\); it gives the same extra divisibility with \(a\circ p^2\) proportional mod 2 to \(a\circ p\), and similarly on the other side. All other supplies cost at least 19. Thus \(v_2(\det F)\ge19\). For \(r=4\), \(F\equiv-S\bmod16\). A binary four-by-four determinant has absolute value at most 3: adjoin a border of ones to the sign matrix \(J-2S\), then clear the border to get \(16\det S\) up to sign and use the five-row Hadamard bound \(5^{5/2}\). This proves the rank-four valuation.

## The flat sign table keeps the full bordered Wronskian

If \(S=0\), row and column signs remove the mixed branch from the determinant. Use \(X_i=\alpha_i/4,\ Y_j=\beta_j/4\), all even. For the analytic root series, the coefficient at \(X^uY^v\) is
\[
 -s_{00}\frac{(-2/R)^u}{u!}\frac{(-2/R)^v}{v!}\mu_{u+v},\qquad
 \mu_0=-1,\quad \mu_{m+1}=(2m-1)\mu_m .
\]
This includes the zero indices, unlike the curvature determinant. Row and column factorial factors have valuations \(\operatorname{popcount}(u)\) and \(\operatorname{popcount}(v)\). Every five-by-five minor of the full moment matrix is divisible by \(2^{15}\): after removing an odd factor \(\mu_u\), the entry at column \(v\) is a monic polynomial of degree \(v\) in \(2u\). Hence the alternating determinant is divisible by the Vandermonde in \(2u\). For integer \(u\) the Vandermonde in \(u\) is divisible by \(\prod_{j=0}^{4}j!\), using the binomial-polynomial basis. These divisibilities are exact for row and column tuples \(0,1,2,3,4\).

Expand by Cauchy–Binet twice and divide by \(V_XV_Y\). The spatial alternant quotient for an index tuple \(u\) is integral homogeneous of degree \(\sum u_j-10\); evenness of the nodes supplies that many additional factors of two. The five smallest weights \(u+\operatorname{popcount}(u)\) are exactly the block \(u=0,1,2,3,4\), with weights \(0,2,3,5,5\). Thus the two leading tuples uniquely attain \(15+2(0+1+1+2+1)=25\). The other terms are strictly more divisible and converge, so the divided determinant has valuation exactly 25. Undoing the factors of 4 on 20 differences proves \(v_2(\det Z)=v_2(V_xV_y)-15\). Each node Vandermonde has at least \(30+5=35\) bits by the same integer factorial divisibility, hence at least 55 in the full determinant.

## Archimedean consequence and scope

For positive roots and increasing distinct nodes, \(\det Z\ne0\). In fact, for the functions \(f_j(x)=\sqrt{x+y_j}\) each initial Wronskian is nonzero: factor \((x+y_j)^{1/2}\) from each column and a nonzero falling factorial from each derivative row to obtain the Vandermonde in \(1/(x+y_j)\). The standard Rolle induction is elementary here: divide by the first function and differentiate; the initial Wronskians of the new list are the old next Wronskians divided by the corresponding powers of the first function. Induction precludes a nonzero combination vanishing at as many distinct points as there are functions.

Double Newton divided differences give
\[
 |\det Z|\le P\,V_xV_y R^{-35/2},\qquad
 P=\frac{42642245}{134217728}.
\]
Indeed each entry of the double Newton matrix at orders \(i,j\) is at most \(R^{1/2-i-j}|(1/2)^{\underline{i+j}}|/(i!j!)\) by the divided-difference mean-value bound in both variables (or the repeated simplex integral). At \(i=j=0\) this is an equality. Every determinant term has exponent \(5/2-20\). The permanent of the resulting rational matrix of derivative constants is the displayed \(P\); this estimate is not claimed sharp.

In particular, **all row/column-separable sign patterns** must satisfy
\[
 \operatorname{oddpart}(V_xV_y)\ \ge\ \frac{4096}{42642245}\,R^{35/2}.
\]
Use the exact dyadic valuation and cancel the full two-part of the node products. Also, the maximum five-node Vandermonde on unit span [computed in the preceding real obstruction](https://github.com/eliottcassidy2000/math/commit/5e10e42edbf6c267492b54abe7245025b962df2b) is \(F=(3/7)^{3/2}(1-3/7)^2/256\). Consequently, the product of the two spans is at least \((2^{55}/(P F^2))^{1/10}R^{7/4}>248.15R^{7/4}\) for all separable patterns. The earlier full common-branch curvature obstruction is stronger there; the new scope is mixed branches and their rank filtration. For rank four the local valuation can genuinely be as low as 4, so any attempt to impose the high-valuation estimate on all *positive integer* grids must use more than the unconstrained local branches.

## Exact replay

The following check exhausts the \(2^{16}\) marked sign masks on a five-by-five local box. The minimal valuations by rational rank \(0,\ldots,4\) are \(56,23,13,8,4\); full-rank masks split into 20,160 of valuation 4 and 2,400 of valuation 5. A local signed root table is not a positive integer factor-difference grid.

```js
function det(A){
 if(!A.length)return 1n;
 if(A.length===1)return A[0][0];
 let v=0n; for(let j=0;j<A.length;j++)if(A[0][j])
 v+=(j%2?-1n:1n)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j)));
 return v;
}
function val(x){if(!x)return Infinity;let v=0;while(!(x&1n)){x>>=1n;v++;}return v;}
function rank(S){
 if(det(S))return 4;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(det(S.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j))))return 3;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let r=0;r<4;r++)for(let s=r+1;s<4;s++)if(S[i][r]*S[j][s]!==S[i][s]*S[j][r])return 2;
 return S.some(r=>r.some(Boolean))?1:0;
}
function root(a,precision=100){let u=1n;for(let b=3n;b<=precision;b++)if(((u*u-a)>>b)&1n)u+=1n<<(b-1n);return u;}
const vander=xs=>xs.reduce((acc,z,i)=>acc+xs.slice(0,i).reduce((sum,t)=>sum+val(z-t),0),0);
const X=[0n,8n,16n,24n,32n], Y=[0n,8n,24n,32n,56n], R=1n;
const Q=X.map(x=>Y.map(y=>root(R+x+y)));
let distribution={}, minima=Array(5).fill(Infinity),witnesses=[];
for(let m=0;m<65536;m++){
 const S=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt(m>>(4*i+j)&1)));
 const r=rank(S), e=val(det(S));
 const Z=Q.map((row,i)=>row.map((z,j)=>i&&j&&S[i-1][j-1]?-z:z));
 // Subtract first row and column, with unit pivot Z[0][0] cleared.
 const H=S.map((row,i)=>row.map((_,j)=>(Z[0][0]*Z[i+1][j+1]-Z[i+1][0]*Z[0][j+1])/2n));
 const v=4+val(det(H));
 if(r===4&&v!==4+e||r===0&&v!==vander(X)+vander(Y)-15||v<[55,23,13,8,4][r])throw Error([m,r,e,v].join());
 if(v<minima[r]){minima[r]=v;witnesses[r]=m;}
 const key=r===4?'full:'+e:'rank:'+r;distribution[key]=(distribution[key]??0)+1;
}
return {distribution,minima,witnesses};
```
