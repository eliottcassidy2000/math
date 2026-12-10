# Seven unpaired octahedral slots below the square-root scale

For every ε>0, every residue modulo every M≥2 is a sum of seven positive octahedral numbers with all indices O_ε(M^(9/19+ε)). All seven indices may be required to be divisible by 3. For H=ceil(M^(9/19+δ)) with fixed sufficiently small δ>0, the corresponding ordered representation count in parameter box [1,H]^7 is ≫_δ H⁷/M, uniformly in the target.

This leaves the symmetric-pair model of the [fixed-center 5/8 theorem](pollock_octa_seven_one_center_short_box_20261210.md), and uses [Cauchy's five-tetrahedron 4/7 argument](https://github.com/eliottcassidy2000/math/commit/eac49df73e3599dbdd5ba266804c7e376aa07429) as its starting point. The new input is that the short-interval cubic collision bound persists even when H<√d: above that cutoff, both inverse variables are pinned in the same marked CRT scale (with potentially different classes). The underlying [integer octahedral problem](https://doi.org/10.1112%2Fjlms%2Fjdv061) is not resolved by this theorem.

Put F(x)=O(3x)=18x³+x. It is an isometric permutation modulo every 2- or 3-power by factoring F(x)−F(y) and reading its unit difference quotient. At all other primes its derivative is a quadratic with at most two simple roots. Write C_d(a) for its complete Fourier sum and S_d(a) for its sum on [1,H].

## 1. Complete local mass

As in the five-slot argument, the cubic Weil estimate at p≥5 and the elementary stationary lift at p^e give |C_d(a)|≤2^ω(d)√d for primitive a, including zero primitive sums at 2 and 3. In the lift, split the last floor(e/2) digits to impose the critical derivative, and use a one-variable nondegenerate quadratic Gauss sum in the middle digit when e is odd and e≥3. All critical derivatives are simple at p≥5.

The complete normalized density of seven terms is

    σ_M(t)=Σ_(d|M) Σ_(a mod d)^* e_d(−at)(C_d(a)/d)^7.

Its absolute tail after fixed Z is uniformly O(Σ_(d>Z)128^ω(d)d^(−5/2))=o(1). It is bounded below uniformly in t and M. For p≥5 the complete count mod p, after normalization, is 1+O(p^(−5/2)) by the primitive bound, and at most 2^7 tuples have every derivative zero. Each nonsingular tuple lifts with normalized weight unchanged at every power. At small primes we need one such tuple for every target. For p≥7 the image of nonsingular arguments has size at least ceil((p−2)/3), whose sevenfold sum fills the field by Cauchy–Davenport (also at p=7). At p=5 the nonsingular arguments 0,2,3 have images 0,1,4, again enough. At 2,3 there is complete permutation. The CRT product lower bound follows.

## 2. Mark both inputs when a critical scale exceeds the interval

We prove for any d>H, even d>H²,

    #{1≤x,y≤H : F(x)=F(y) mod d} ≪_η H d^η.

At p^e||d with p≥5, split according to y's derivative. For nonsingular y use j=0, impose no x or y class restriction, and note that for each fixed x at most three nonsingular y classes lift. Otherwise choose the unique simple critical lift s in y's residue ball; F'(s)=0 and s is a unit. There is an exact identity

    F(y)−F(s)=18(y−s)²(y+2s).

In that ball y+2s is a unit. Taking j=min(v_p(y−s), floor(e/2)), we have y≡s mod p^j. The equality F(x)=F(y) mod p^e gives v_p(F(x)−F(s))≥2j, so x is in one of the two classes s,−2s modulo p^j: the factors x−s and x+2s cannot both be nonunits. Also the number of such y classes modulo p^e for each x is O(p^j). Indeed the change z↦z sqrt(1+z/(3s)), with z=y−s, is an isometric bijection on pZ_p and turns the displayed identity into a unit times a square. For a nonzero square target of valuation 2j<e the number of roots is at most 2p^j, and for the zero target it is p^floor(e/2). The depth-one case with j=0 is trivially covered. At 2,3 the fiber size is one; set j=0 and do not require a marked class.

Fix the local branch types and levels j, and form v=∏_p p^j. At most C^ω(d) possibilities specify the pair of marked residue classes of (x,y) mod v. If v≤H, there are O(H/v) x's per marked class. For each x there are at most C^ω(d) v eligible y residues mod d; the box H<d uses each at most once. Hence the contribution is O(C^ω(d)H). If v>H, the x restriction alone no longer gives H/v; instead **each marked x class and each marked y class now contains at most one box input**. Since the two class labels were kept throughout, this branch contributes at most C^ω(d), not O(v). Summing over branch and level choices, at most C^ω(d)τ(d) up to absorbing a constant, gives O_η(H d^η). The new estimate also holds on any common translated interval of length H, without needing the marked residues to sit near an endpoint.

Orthogonality now gives Σ_(a mod d)|S_d(a)|² ≪_η d^(1+η)H throughout d>H.

## 3. Weyl ranges and the new exponent

As in the five-slot proof, group box Fourier terms by reduced denominator d|M before dividing by M. Fix Z large enough for the complete tail to be smaller than a fixed fraction of the local lower bound. The d≤Z sums approximate H·C_d(a)/d with O_Z(1) error; together they supply H⁷σ_M(t) up to the omitted complete tail and O_Z(H⁶). For Z<d≤H^(2/3), period splitting gives O(2^ω(d)H/√d) and an absolute sum controlled by the same small tail. For H^(2/3)<d≤H, [classical cubic Weyl](https://www.math.purdue.edu/~twooley/publ/1995%20tws.pdf) gives O_η(H^(1+η)d^(−1/4)); summing the seventh powers over primitive a gives O_η(τ(M)H^(7+7η−1/2)), negligible after choosing η small. The cubic denominator d/gcd(d,18) is within an absolute factor of d.

For d>H the inequality gives the two-term bound

    |S_d(a)| ≪_η H^η (H^(3/4) + H^(1/4)d^(1/4)).

Apply it only to five powers and use the new collision estimate for the last two. After summing over d|M, the total absolute error in this range is at most

    O_η(M^(1+2η) H^(19/4+5η) + M^(9/4+2η) H^(9/4+5η)).

Indeed the first part uses dH·H^(15/4), and the second dH·d^(5/4)H^(5/4); divisor factors are absorbed in the displayed exponents. The second term dictates the bound H≫M^(9/19), and the first merely H≫M^(4/9). With the stated δ choose η small so both errors are o(H⁷). After division by M the representation lower bound follows; finitely many smaller cases are absorbed by a full positive residue system. In particular the crucial denominators d>H² are treated by the two-marked-variable bound rather than by assuming the interval reaches the square-root scale.

## Replay and archive transfers

The finite replay checks marked critical and regular branches by brute enumeration in the regime d>H², including a translated box. Its purpose is to check the new two-variable classification, not to estimate asymptotic constants.

~~~js
const mod=(x,p)=>(x%p+p)%p;
const F=x=>18n*x*x*x+x;
const val=(x,p,e)=>{if(x===0n)return e;let v=0;while(v<e&&x%p===0n){x/=p;v++;}return v;};
let marked=0;
for(const [p0,e,H,start] of [[5,4,15,1],[7,4,16,1],[7,5,30,71],[11,4,25,60],[13,5,35,85]]){
  const p=BigInt(p0),d=p**BigInt(e);
  const crit=[];
  for(let r=0n;r<p;r++)if(mod(54n*r*r+1n,p)===0n){
    let s=r,step=p;
    for(let j=1;j<e;j++){
      s=Array.from({length:p0},(_,k)=>s+BigInt(k)*step)
        .find(t=>mod(54n*t*t+1n,p*step)===0n);
      step*=p;
    }
    crit.push(s);
  }
  for(let i=0;i<H;i++)for(let j=0;j<H;j++){
    const x=BigInt(i+start),y=BigInt(j+start);
    if(mod(F(x)-F(y),d)!==0n)continue;
    const s=crit.find(r=>mod(y-r,p)===0n);if(s===undefined)continue;
    const v=p**BigInt(Math.min(val(y-s,p,e),Math.floor(e/2)));
    if(mod(y-s,v)!==0n || (mod(x-s,v)!==0n&&mod(x+2n*s,v)!==0n))throw Error("missing mark");
    marked++;
  }
}
console.log(marked,"critical collisions checked");
~~~

- [Tournament shadow compression](https://github.com/eliottcassidy2000/math/commit/1422ea652671d9af20b522f38f0b03116497635b) suggests keeping the retained signature of both inputs. Here y's mark is the difference between a large spurious cost and one actual available input.
- [Helly scale accounting](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa) charges the scale seen by a certified class. Here the correct division changes at v=H, not at a global d cutoff.
- [Pell covariance audit](https://github.com/eliottcassidy2000/math/commit/036b25e967b742457a9f451438d374cf8b170741) motivates treating collisions as genuine paired observations instead of charging a worst possible inverse fiber at every x.
