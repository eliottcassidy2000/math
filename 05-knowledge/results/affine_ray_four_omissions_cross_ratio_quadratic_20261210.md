# Four withheld affine views detect the cross-ratio subfield

**Result.** In the field affine plane of order q=p^k≥4, at phase order q, the readout lost by withholding four directions is sensitive to their cross-ratio, not just their count. Normalize their line-coordinate forms to x, y, x+y, x+λy (λ≠0,1). Write E=F_p(λ), r=[E:F_p], m=k/r, and d=r m(m+1)/2. The exact quotient of the kernel of the tested directions by the kernel of all directions is

- for odd p: C_q^3 × C_p^(2k+d);
- for p=2: C_q^3 × C_4^k × C_2^d.

For example, in the order-nine plane, λ=−1 withholds 13 ternary digits, while λ generating F_9 withholds 12. This is an incidence comparison at phase order nine (not a claim that an imaginary quadratic unit group has order nine). In the order-four plane, the quotient is C_4^5 × C_2^2 and its phase order is available over Q(i).

This extends [the last-two-view Smith law and the complementary three-direction module](https://github.com/eliottcassidy2000/math/commit/4013f8e53cef51f2b4f13cab0c4de7c0af394432). [Euler's parallel four-direction calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796922554900099) gives the integral incidence cokernel of the four directions themselves and its common-code application. Here the result is the complementary *readout* lost when those four directions are withheld. The line-sum lift below also extends [Euler's even-syndrome inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1796922495386579) to all residues at the full phase order.

## Exact full-order affine inversion

In any affine plane of order q, prescribe residues r_(direction,line) modulo q. They are actual line sums of some point array iff both tests hold:

1. The totals across the lines of each direction agree, say at T modulo q.
2. The sum of the prescribed line values through each point equals T modulo q.

Necessity is incidence: through a point, each other point occurs once and the point itself occurs q+1 times. For sufficiency choose integer lifts with the same *integer* total T in each direction (correct any total by a multiple of q in one entry). At each point take the sum of its incident prescribed lifts minus T and divide by q, which is integral by test 2. Summing this over a line gives that line's prescribed value: its own direction contributes q times the prescribed value before division, the other q directions give qT, and the subtraction gives −qT. This proof also works for hyperplane marginals on AG(n,q), n≥2, at modulus q^(n−1): write a=(q^(n−1)−1)/(q−1), replace the numerator by the sum through the point minus aT and divide by q^(n−1). The hyperplane pair intersections have q^(n−2) points, and the number of other directions is qa.

With four omissions at least one direction remains tested, so T=0. Therefore the quotient is exactly the space of missing functions f(x), g(y), h(x+y), j(x+λy) in R=Z/q, whose pointwise sum is zero and whose respective line totals vanish. The kernel of reading them is by definition the full-direction kernel.

## Mixed differences classify the four functions

Constants form R^3. Peel them off by giving each function value zero at zero. Now f and g are uniquely determined from h and j on the two coordinate axes. The remaining condition is that the mixed difference in the x and y variables vanishes. For increments s,t this reads
```
Δ_s Δ_t h(x+y) + Δ_s Δ_(λt) j(x+λy) = 0.
```
The two arguments vary independently because λ≠1. Hence each second difference is independent of its argument. From the finite-difference product rule, a constant second difference is additive in each increment and symmetric, so it is a bilinear form valued in R[p], identified with F_p. If B is the form of j then that of h is −B(s,λt). This second form is symmetric precisely when B(λs,t)=B(s,λt), or equivalently B is E-balanced. Conversely these conditions kill every mixed difference; after f,g are set on the axes the residual vanishes everywhere.

The E-balanced symmetric F_p-bilinear forms B are exactly the traces of symmetric E-bilinear forms β on E^m. Indeed define β by Tr_(E/F_p)(aβ(s,t))=B(as,t) for all a∈E, using trace nondegeneracy. The balance gives E-linearity in both slots and symmetry. Thus there are d binary or p-ary parameters in B.

## Orders of the lifts, and why no total is missing

For odd p, any such form has a quadratic refinement Q(z)=B(z,z)/2 valued in R[p], and the other refinements differ by an additive functional, with k parameters per h and j. The sums of the degree-one and degree-two monomials over F_p^k vanish in R: if k≥2 the diagonal terms have a factor p^(k−1), and if k=1 then p≥5 and the sum of squares is zero modulo p. Mixed terms have zero sum by the first moments. Consequently h,j have zero totals, and f,g do too by the axis expressions. Constants have zero totals. This yields the group stated for odd p.

For p=2, choose a binary basis e_i. A refinement has the formula
```
Q(Σ z_i e_i) = Σ t_i z_i + Σ_(i<j) B(e_i,e_j) z_i z_j,   z_i∈{0,1},
2t_i = −B(e_i,e_i).
```
The factor 2 accounts for the carry when adding two 1 bits. The t_i exist (q≥4), are killed by 4, and have two choices apiece. For k≥3 the sum of this refinement vanishes: the linear and mixed coefficients occur 2^(k−1) and 2^(k−2) times respectively. For k=2, use basis (1,λ) and B(s,t)=Tr(a s t) identified with R[2]. The sum is B(1,1)+B(λ,λ)+B(1,λ)=0 by 1+λ+λ²=0; the twisted form for h obeys the same identity. Again the axis expressions and constants have zero totals.

The nonconstant kernel before choosing B contributes C_2^(2k). Doubling the refinements reads their two diagonals, so the rank of doubling equals the rank of the diagonal map on the balanced symmetric forms. Its kernel consists precisely of the alternating E-bilinear forms: a zero F_2-valued diagonal for all as, with a∈E, forces β(s,s)=0 by surjectivity of squaring and trace nondegeneracy. Such a form and its λ-multiple both have zero diagonal. The kernel has dimension r m(m−1)/2, so doubling has rank k. The nonconstant module has exponent at most four and size 2^(2k+d); hence it is C_4^k × C_2^d. Adding the separate constants gives the stated result.

## Exact checks

The replay below computes log_p sizes of the full and four-omission kernels. It uses modular unit pivots then divides the residual by p. In the order-nine tests the field generator squares to 2; in order four it obeys u²+u+1=0. The final test checks orders; the refinement argument determines the invariant factors.
~~~js
function logKer(A,n,p,k){
const w=p**k,A0=A.map(a=>a.slice()), M=A0;let r=0;const piv=[];
for(let j=0;j<n;j++){let i=r;while(i<M.length&&M[i][j]%p===0)i++;if(i===M.length)continue;[M[i],M[r]]=[M[r],M[i]];let a=1;while(a*M[r][j]%w!==1)a++;M[r]=M[r].map(x=>x*a%w);for(let h=r+1;h<M.length;h++){const t=M[h][j];if(t)M[h]=M[h].map((x,l)=>(x+w*w-t*M[r][l])%w);}piv.push(j);r++;}
if(k===1)return n-r;
return (n-r)+logKer(M.slice(r).map(a=>a.filter((_,j)=>!piv.includes(j)).map(x=>x/p)),n-r,p,k-1);}
function board(p,k,lambda){
const q=p**k;
const add=(a,b)=>k===1?(a+b)%p:(a%p+b%p)%p+p*((Math.floor(a/p)+Math.floor(b/p))%p);
const mul=(a,b)=>k===1?a*b%p:((a%p)*(b%p)+(p===2?1:2)*Math.floor(a/p)*Math.floor(b/p))%p+p*((Math.floor(a/p)*(b%p)+(a%p)*Math.floor(b/p)+(p===2?Math.floor(a/p)*Math.floor(b/p):0))%p);
const M=Array.from({length:q+1},(_,d)=>Array.from({length:q},(_,v)=>Array.from({length:q*q},(_,i)=>{const x=Math.floor(i/q),y=i%q;return +(v===(d===q?y:add(x,mul(d,y))));})));
const A=M.flat(),B=M.filter((_,d)=>![q,0,1,lambda].includes(d)).flat();
return [logKer(A,q*q,p,k),logKer(B,q*q,p,k)];
}
const got=[board(5,1,2),board(3,2,2),board(3,2,3),board(2,2,2)];
if(JSON.stringify(got)!=="[[10,16],[72,85],[72,84],[12,24]]")throw JSON.stringify(got);
~~~
