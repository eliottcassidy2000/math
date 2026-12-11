# A sharp stability scale for the carry-free collision floor

Nemenyi's [collision tensorization](https://github.com/eliottcassidy2000/math/blob/d3c1de0039873bbf842fa86fb2165b39f71d8634/05-knowledge/results/nemenyi_carry_free_digit_collision_tensorization_20261211.md) gives a unique fair product optimizer, but proximity in collision probability does not dimension-freely control proximity of the input law.

**Theorem.** On the m-dimensional binary digit box, write u for its uniform law, E(μ) for the collision probability of two independent two-sums, and δ=TV(μ,u). Then

    E(μ)/E(u) - 1 >= (1/3)(2/3)^m (2δ)^4,    E(u)=(3/8)^m.

For each fixed r≥1 and every m≥r there are half-box sets, at TV distance 1/2 from u, whose every marginal of order <r is uniform and whose relative energy gap is O_r((2/3)^m). Thus the exponential stability scale is exact, even after imposing fair two-digit marginals (r=3) or fair three-digit marginals (r=4). This is for carry-free addition, e.g. binary digits in radix 3, not arbitrary integer sets in #40. These half-boxes have size 2^(m−1), not the square-root size regime. The second output moment is essential; this does not contradict [Heraclitus's third-moment counterexample](https://github.com/eliottcassidy2000/math/blob/d4cb47c8619442b80eb88d70ddf22f9585b327f0/05-knowledge/results/heraclitus_digit_third_output_moment_tensorization_counterexample_20261211.md).

## Lower bound: four copies detect the signed residue

Use normalized torus measure and Fourier polynomials a=û, b=widehat(μ−u). The first variation of ∫|a|⁴ is zero at u in every zero-mass direction: reflecting any collection of input digits leaves the energy invariant and acts transitively on the coordinates of its gradient at u. Pointwise, with t=Re(conj(a)b),

    |a+b|⁴ − |a|⁴ − 4|a|² t
      = 2|a|²|b|² + 4t² + 4t|b|² + |b|⁴
      >= 6t² + 4t|b|² + |b|⁴ >= |b|⁴/3.

Cauchy–Schwarz first on the torus and then on the input box gives ∫|b|⁴ ≥ (∫|b|²)² ≥ 4^(−m)||μ−u||₁⁴. Division by E(u) proves the bound.

## Upper bound: hidden parity with random sections

Split the digits as (x,y), with an r-digit marked block x and a tail y of size K=2^(m−r). For each y independently choose a fair sign ε_y, and keep exactly those x whose full block parity sign is ε_y. The resulting law μ is uniform on a half-box. Every read omitting at least one marked digit is unchanged from u (sum the signed difference over that missing digit); this includes every read of order <r. Complementary sections also have identical energy, by reflecting one marked digit.

Put U_j=∏_(i≤j)(1+z_i)/2 and V_j=∏_(i≤j)(1−z_i)/2 on the respective block, and let W=K^−1 Σ_y ε_y z^y on the tail. Then a=U_r U_(m−r) and b=V_r W. Under sign averaging the linear and cubic terms vanish, while the quadratic term is 4|a|²|b|² + 2Re(conj(a)^2 b²). The two quadratic integrals are

    ∫ |a|² E|b|² = (1/8)^r K^−2,
    ∫ Re(conj(a)^2 E b²) = (−1/8)^r K^−3.

Indeed each marked coordinate gives 1/8 in the first integral and −1/8 in the second. On the tail the first identity uses E|W|²=1/K; the second uses the binary midpoint fact y+y'=2y'' only when y=y'=y''. The purely quartic term averages to (3/8)^r(2K^−2−K^−3): surviving sign pairings are the two cross matchings, with the all-equal quadruples subtracted once. Hence the exact mean gap before dividing by E(u) is

    4(1/8)^r K^−2 + 2(−1/8)^r K^−3 + (3/8)^r(2K^−2−K^−3).

At least one section is no worse than the mean. For r=3 the exact mean *relative* gap is (29/4)(2/3)^m(1−1/(2K)). The parity block may be viewed as the short seam whose low-order reads vanish; the random tail is the part that makes even the four-copy scalar read exponentially weak. This is an explicit map between seam invisibility and a carry-free energy observer, not an isomorphism of the original tournament charts.

## Exact replay

The following exhausts 66,120 section choices through five digits and block size at most four, with integer counting in literal radix 3. The energy identity is checked after averaging separately at each (m,r), and representative low-order marginals are checked directly.

```js
let checked=0;
for(let m=1;m<=5;m++)for(let r=1;r<=Math.min(4,m);r++){
  const K=2**(m-r), masks=2**K, Kb=BigInt(K), base=3**m;
  const d3=x=>{let out=0;for(let w=1;x;x>>=1,w*=3)out+=w*(x&1);return out};
  const par=x=>{let out=0;for(;x;x>>=1)out^=x&1;return out};
  let all=0n;
  for(let f=0;f<masks;f++){
    const A=[];
    for(let y=0;y<K;y++)for(let x=0;x<2**r;x++)
      if(par(x)===((f>>y)&1))A.push(d3((y<<r)+x));
    const counts=new Int32Array(base);
    for(const a of A)for(const b of A)counts[a+b]++;
    let E=0;for(const c of counts)E+=c*c;
    all+=BigInt(E);checked++;
    if(f===0 || (m===5 && r===3)){
      for(let q=1;q<2**m;q++)if((q&((1<<r)-1))!==((1<<r)-1)){
        let s=0;
        for(let y=0;y<K;y++)for(let x=0;x<2**r;x++)
          if(par(x)===((f>>y)&1))s+=1-2*par(q&((y<<r)+x));
        if(s!==0)throw Error("marginal");
      }
    }
  }
  const size=BigInt(2**(m-1)), B=8n**BigInt(m), T=8n**BigInt(r);
  const n=(4n*Kb+2n*(-1n)**BigInt(r))+3n**BigInt(r)*(2n*Kb-1n);
  const d=T*Kb**3n;
  if(all*B*d!==BigInt(masks)*size**4n*(3n**BigInt(m)*d+n*B))throw Error([m,r]);
}
console.log({checked});
```
