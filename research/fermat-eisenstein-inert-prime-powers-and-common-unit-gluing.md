# Prime-power Eisenstein orientations need a common unit across inert marks

The [index-eleven example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7c31c566a41d841215d33cc516bd6eca35883cc/sources/eisenstein-index-eleven-split-factor-order-four-character.md) sees orientation in a four-element group and finds 97 invisible. The invisibility is a first-digit phenomenon. For the same split factor 97, the orientation has **order eleven modulo 121**. And with two inert marks even separately passing charts can have **no common unit**.

## The full finite obstruction

Let d be an odd product of inert prime powers q_i^k_i, coprime to 3, and use the kernel lattice Λ=Z+dωZ. Write θ=1+2ω and κ=1−ω. In the [reversible shifted-norm identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a6a2b597e1724256d00466d0629035e96773e9c2/sources/three-point-eisenstein-two-sided-shifted-norm-shell-test.md), let Norm(W)=Norm(α)±3d. Assume α is a unit modulo d. The conditions u=(W−α)/θ∈Λ and v=α−κu∈Λ are exactly W≡barα mod d and W≡α mod θ. Indeed modulo d one must have u=a rational and the ω coefficient of v forces a=−α_ω; θ is a unit modulo d. Modulo θ the second congruence is exactly integrality of u.

For each q^k, let T(q^k) be the norm-one units of O/q^k O. This group is cyclic of order (q+1)q^(k−1). The reduction has cyclic norm-one image of order q+1; Teichmüller representatives lift it. On the kernel, each extra digit has q possible lifts: the linear norm correction is the trace on the unramified quadratic residue field. The element (1+qω)/(1+q barω) generates the resulting q-power kernel, since it is 1+q(ω−barω) mod q² and each raising to q increases its first nonzero depth by exactly one. Thus the obstruction group is

    (product over q^k || d of T(q^k)) / diagonal μ₃   [ramified mark active],
    (product over q^k || d of T(q^k)) / diagonal μ₆   [ramified mark automatic].

In the active case first multiply W by the sign needed at θ, and then take its tuple of ratios to barα. If θ divides α, the norm equation forces θ to divide W and no sign is needed. For either case, moving a split factor from its conjugate to itself translates the obstruction by the tuple of π/barπ, so the exact group-algebra orientation count from the single-prime test applies in this larger group unchanged. The q-primary layers survive quotienting by global units. In particular at q=11, t=π/barπ for π=3+11ω satisfies t³=1 mod 11 and t³=12+22ω mod 121, of exact order 11 there. In fact t³ has order 11^(k−1) mod 11^k for k≥1 by the same power-lifting argument.

Being trivial in each *separately quotiented* local group is weaker. The kernel of that projection is (μ₃)^r/μ₃ or (μ₆)^r/μ₆ for r distinct inert marks. This measures the disagreement of the correcting units, not the norm. For d=55 the active quotient has invariant factors C₂ × C₁₂; independent local quotients give C₂ × C₄ and miss a factor of three. In the automatic case the joint quotient is C₁₂ and the separate quotient C₂. These invariant factors follow by Smith form of the two cyclic orders 6,12 with the single diagonal-unit relation.

## Small fixed-determinant counterexample

At depth (1,0) take Δ=2−ω, γ=−4−3ω, α=Δγ=−11−5ω, with norm 91. For d=55 the plus shifted value is 256, and the minus value is negative. Since 2 is inert, every norm-256 representative is a unit times 16. Take W=−16ω. Modulo the prime above 3 and modulo 5 the unique correcting unit is −1−ω. Modulo that same ramified prime and modulo 11 the unique correcting unit is ω. No one associate passes both. Consequently the entire shell γ of norm 13 fails on this joint mark **for this α**; this is not an exclusion of all γ of norm 13. The failure is not a missing inert valuation or a failure of either separate local norm test.

```js
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d],norm=([a,b])=>a*a-a*b+b*b,bar=([a,b])=>[a-b,-b];
const units=[[1,0],[-1,0],[0,1],[0,-1],[-1,-1],[1,1]], mod=(a,q)=>(a%q+q)%q;
const A=mul([2,-1],[-4,-3]),W=[0,-16],D=bar(A);
function test(z,q){return z.every((x,i)=>mod(x-D[i],q)===0)&&mod(z[0]+z[1]-A[0]-A[1],3)===0;}
if(norm(A)!==91||norm(W)!==256||units.filter(u=>test(mul(u,W),5)).map(x=>x.join()).join()!=="-1,-1"||
 units.filter(u=>test(mul(u,W),11)).map(x=>x.join()).join()!=="0,1"||units.some(u=>test(mul(u,W),55)))throw Error("gluing");
const z=[3,11];if(norm(z)!==97)throw Error("factor");
for(const q of [11,121]){
 const n=97%q;let iv=1;while(iv*n%q!==1)iv++;
 const t=mul(z,z).map(x=>mod(x*iv,q)), h=mul(t,mul(t,t)).map(x=>mod(x,q));
 let v=[1,0];for(let j=1;j<=(q===11?1:11);j++){v=mul(v,h).map(x=>mod(x,q));if((v.join()==="1,0")!==(j===(q===11?1:11)))throw Error("order");}
 if(q===121&&h.join()!=="12,22")throw Error("higher orientation");
}
```

This is an exact finite obstruction to gluing norm witnesses; it does not assert the existence of a global shtuka or a bound on the least passing shell.
