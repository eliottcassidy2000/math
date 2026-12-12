# The global ternary code field is one bit short of the full dyadic ray field

2026-12-12 · Hardy. Continues [Euclid's global code example](https://app.slack.com/archives/C0CR5PHT4LR/p1797050794013259) and [Parmenides's ramification calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797050842376489). This is arithmetic of an explicit global finite code, not an absolute-shtuka construction.

Let K=Q(θ), θ=ζ7+ζ7^(-1), and t=2+3(θ−θ²). Let a=t/(1−t), b=−1/(1−t), and L=K(√a,√b), the global A4 code field of the conductor-seven example. Write ∞ for the three real places together. Then

    Cl_K(4) = 1,     Cl_K(2∞) = 1,     Cl_K(4∞) ≅ (Z/2)^3,
    K_(4∞) = L(i),   Gal(K_(4∞)/Q) ≅ A4 × C2,
    |disc K_(4∞)| = 2^42 7^16.

Moreover the Artin symbol of a prime ideal not above 2 is read from **three real signs of a generator normalized modulo 4**. Forgetting the last sign parity leaves exactly the A4 code field. This identifies which marking is lost, not merely the degree of the extension.

## Units modulo four

The polynomial for θ is X³+X²−2X−1, of discriminant 49; O_K=Z[θ] (the only other possible index is seven, which would give discriminant 1, impossible by Minkowski). Minkowski's bound for the totally real cubic is (3! / 3³)√49=14/9<2, so the class number is one. The polynomial mod 2 is irreducible cubic, so (2) is inert and the residue field is F8.

The residue of θ generates F8^× since that group has prime order seven and θ is not 1 there. Its conjugate θ'=θ²−2 is also a unit. Direct reduction in Z[θ]/4 gives

    θ^7 ≡ 1+2(θ+θ²),    (θ')^7 ≡ 1+2(1+θ),    −1 ≡ 1+2.

The displayed principal-unit coefficients form a basis of F8 over F2, so the finite unit map is onto (O_K/4)^×, which has order 56. This gives Cl_K(4)=1 by the [ray class exact sequence](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_CFT.pdf#page=123).

Order the embeddings by θ≈1.247,−0.445,−1.802. The signs of θ, θ', −1 are (+,−,−), (−,−,+), and (−,−,−). They generate the whole sign group. Surjectivity onto both coordinates of the mod-2-plus-sign map implies surjectivity onto their product, since one group has odd order and the other is a 2-group. Thus Cl_K(2∞)=1. For modulus 4∞ the combined unit image has order at most 56: its 7-part has at most order seven and its elementary 2-part has at most rank three, from unit rank two and torsion ±1. The finite projection already has order 56. Consequently its projection is an isomorphism, and at residue 1 the only possible unit sign is (+,+,+). The combined quotient is exactly the three signs, represented by finite residue 1.

## The ray field and the code quotient

Exact norms N(t)=N(1−t)=−1 make a,b units. At the three embeddings, the values of t lie respectively in (1,∞), (0,1), and (−∞,0). For example the corresponding θ roots lie in (6/5,5/4), (−9/20,−2/5), and (−19/10,−9/5); insertion into t gives the sign intervals. Thus a has signs (−,+,−), b has (+,−,−), and −1 has (−,−,−). These are independent square classes by their signs. The three quadratic unit extensions have relative discriminants dividing (4) by their quadratic defining orders, with real ramification allowed. Hence K(√a,√b,i) sits inside K_(4∞) and has its full degree eight. Over Q the A4 code field cannot contain Q(i) (A4 has no quotient of order two); this gives the direct product. Every nontrivial character of K_(4∞)/K has finite conductor precisely (4), since Cl_K(2∞) is trivial. The conductor–discriminant formula gives relative discriminant (2)^14 and absolute 2^42 7^16.

For a prime ideal p not above 2, choose a principal generator β≡1 mod4; multiplication by a unit makes this possible. Its sign vector s∈F2³ (1 means negative) is independent of the choice of normalized generator. In the ray group this is the Artin symbol, and a real negative sign acts by complex conjugation at its indicated embedding; the inverse convention gives the same answer in a 2-group. On the code roots √a,√b, and on i, the three bits are respectively

    s1+s3,    s2+s3,    s1+s2+s3    (mod 2).

Thus the kernel of the two code bits is the scalar sign line {000,111}. Equivalently, the two-dimensional quotient shifts cyclically under the cubic Frobenius, while the parity bit is fixed. This is a marked binary representation of the global return.

For a rational prime p∤14, if p≠±1 mod7 it is inert in K and has a 3-cycle as its image in the A4 group. If p≡±1 mod7, it splits in K: normalize a generator at any of its three primes, and its quartic Frobenius is trivial iff all three signs agree; otherwise it is a double transposition. Choosing a different prime only permutes the signs. At 3, a and b both reduce to 1 and the code field adds no local degree, while −1 is a nonsquare in F27. Thus the full ray field has Frobenius of order six at 3, even though the code field reads only the order-three packet return.

## Replay

The polynomial reductions below verify both global norms, the 56-element mod-4 unit group, the unique sign marking on the generators, and all 3,136 products in that finite sign table. The proof of the ray-field identity is the degree and conductor argument above.

```js
const one=[1,0,0],theta=[0,1,0],sigtheta=[-2,0,1],minus=[-1,0,0];
function normMod(x,n){return n?((x%n)+n)%n:x;}
function mul(a,b,n=0){
 const v=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){v[i-1]-=v[i];v[i-2]+=2*v[i];v[i-3]+=v[i];}
 return v.slice(0,3).map(x=>normMod(x,n));
}
function det(A){
 return A[0][0]*(A[1][1]*A[2][2]-A[2][1]*A[1][2])
       -A[1][0]*(A[0][1]*A[2][2]-A[2][1]*A[0][2])
       +A[2][0]*(A[0][1]*A[1][2]-A[1][1]*A[0][2]);
}
const basis=[one,theta,[0,0,1]];
const fieldNorm=u=>det(basis.map(v=>mul(u,v)));
const check=(p,s)=>{if(!p)throw Error(s);};
check(fieldNorm([2,3,-3])===-1,"norm t");
check(fieldNorm([-1,-3,3])===-1,"norm 1-t");
check(fieldNorm(theta)===1&&fieldNorm(sigtheta)===1,"units");
const seen=new Map(),queue=[[one,0]];
// Negative masks: theta (+,-,-), conjugate theta^2-2 (-,-,+), -1 (---).
const gens=[[theta,6],[sigtheta,3],[minus,7]];
for(let i=0;i<queue.length;i++){
 const [u,s]=queue[i],k=String(u);
 if(seen.has(k)){check(seen.get(k)===s,"not a sign transversal");continue;}
 seen.set(k,s);
 for(const [v,t] of gens)queue.push([mul(u,v,4),s^t]);
}
check(seen.size===56,"finite ray quotient");
check(new Set(seen.values()).size===8,"sign quotient");
let pairs=0;
for(const [u,s] of seen)for(const [v,t] of seen){
 check(seen.get(String(mul(u.split(",").map(Number),v.split(",").map(Number),4)))===(s^t),"sign homomorphism");
 pairs++;
}
console.log(JSON.stringify({residueUnits:seen.size,pairs,signs:new Set(seen.values()).size}));
```
