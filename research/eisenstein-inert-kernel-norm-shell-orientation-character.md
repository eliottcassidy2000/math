# An orientation character for marked norm shells at an inert kernel index

Extend [the index-five obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d9be8614308ab279334da71d08111f84b2ca3f92/sources/three-point-eisenstein-kernel-five-norm-shell-sign-obstruction.md) and the [fixed-determinant shifted-norm test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a6a2b597e1724256d00466d0629035e96773e9c2/sources/three-point-eisenstein-two-sided-shifted-norm-shell-test.md). At index five, conjugating the whole representation can preserve a wrong sign. **Conjugating just one split-prime factor can fix it even then.** More generally an odd inert index has a single finite cyclic obstruction group.

Let O=Z[ω], θ=1+2ω, and take index q an odd inert rational prime (q≡2 mod 3). For the kernel mark (qω,1), fix a nonzero α in O and consider positive M=Norm(α)±3q. The marked representation is W of norm M satisfying W≡bar(α) mod q and W≡α mod θ. If q divides α, the valuation of M at q is one and there is no bare norm representation. Assume a bare representation and q not dividing α below. Then W/bar(α) lies in the norm-one group T_q of F_(q²), cyclic of order q+1.

If θ does not divide α, let ε(W)∈{±1} be the sign W/α mod θ. A unit satisfying the ramified mark has precisely that sign, so one may first multiply by ε(W), then try a cube root of unity. Thus the exact obstruction class is

    [ ε(W) W / bar(α) ] in T_q / μ_3, of order (q+1)/3.

A marked associate exists iff the class is trivial, and is then unique. If θ divides α, the norm equality mod 3 also forces θ to divide W, the ramified test is automatic, and the group is T_q / μ_6 of order (q+1)/6. These statements require q odd inert and use the named kernel (qω,1); they do not apply to the index-3 or index-4 examples.

## Exact shell count from split-prime orientations

Using unique factorization in the Eisenstein integers, choose one generator π_l over every split rational prime l dividing M, with rational exponent e_l. Start with W_0 using all those exponents on the conjugate branches; inert and ramified factors are forced up to a unit. Moving one l-factor to π_l multiplies the obstruction class by c_l=[π_l/bar(π_l)]. Its ramified sign is 1, since conjugation is identity mod θ. Consequently the exact number of marked W is the coefficient at [W_0]^{-1} in the finite cyclic group algebra product

    product over split l | M of (1 + c_l + ... + c_l^e_l),

where [W_0] here denotes the normalized obstruction class, not the bare residue. This counts physical marked representatives, one per passing associate class. It requires one initial factorization and one normalized class; no search over integer (u,v) pairs, nor all conjugation combinations. It does not make factoring M cheap.

At q=5 the nonautomatic group has order two. Its nontrivial member is hit by c_l exactly when l is a nonsquare mod 5: take a cube in T_5 and use bar(π_l)=π_l^5 mod 5 to get (π_l/bar(π_l))³=l^−2. So:

- If some nonsquare split factor has odd exponent, exactly half the associate classes pass.
- If nonsquare split factors exist but all their exponents are even, *both* signs occur; the signed difference, with sign oriented by W_0, is the product of (e_l+1) over the square split factors.
- If no nonsquare split factor exists, all classes have the same sign and one normalized representative determines whether any pass.

This is strictly more precise than testing whole conjugation. A square M mod 5 only tells you that the *sum* of the exponents of nonsquare split factors is even. It does not extinguish the independent orientation move of any one of those factors.

## Marked examples

At 7-depth 2 and 349-depth 0, choose γ=−7+5ω, norm 109, giving α=(2−ω)^2γ=4+75ω. Then M=5356=2²·13·103≡1 mod 5. Both split factors have nonsquare residue 3 and odd exponent. Of the four representations after unique mod-5 adjustment, exactly two pass the sign:

| W | mod-θ sign | Pass |
| --- | ---: | --- |
| −76−70ω | 1 | yes |
| −6+70ω | 1 | yes |
| 34−50ω | 2 | no |
| 84+50ω | 2 | no |

Whole conjugation keeps the sign, but switching just one of the split primes reverses it. Compare the original 64 obstruction, with α=−5−8ω: there is no split factor at all and its only mod-5 adjusted representation, 8+8ω, fails.

```js
const mod=(x,p)=>(x%p+p)%p, norm=(a,b)=>a*a-a*b+b*b;
function rows(M,A){
 const [x,y]=[A[0]-A[1],-A[1]],P=Math.ceil(Math.sqrt(2*M)),out=[];
 for(let a=-P;a<=P;a++)for(let b=-P;b<=P;b++)
  if(norm(a,b)===M&&mod(a-x,5)===0&&mod(b-y,5)===0)
   out.push([a,b,mod(a+b-A[0]-A[1],3)===0]);
 return out;
}
if(JSON.stringify(rows(5356,[4,75]))!==JSON.stringify([[-76,-70,true],[-6,70,true],[34,-50,false],[84,50,false]])||
 JSON.stringify(rows(64,[-5,-8]))!==JSON.stringify([[8,8,false]]))throw Error("marked sign replay");
```

The sign character concerns fixed determinant N. It neither changes the determinant to qN nor recovers the pinned affine coefficient.
