# Farey clock twins are an Eisenstein reflection and a -3 twist

**Scope.** Exact classification for the three independent Brownian exit times with radii a,b,a+b; not a claim about prime-gap drivers. Input: [Lagrange's split-sensitive third cumulant](https://github.com/eliottcassidy2000/math/blob/6211ddbcd3cdeec968256724fbca2a19bdf9e036/research/gilbreath_farey_three_exit_cumulant_identification.md), [the Heron/cumulant cubic](https://github.com/eliottcassidy2000/math/commit/c22c5c604fbbe0babf1611adcebb77a23c2cd51d), and [Hardy's real same-j example](https://github.com/eliottcassidy2000/abstract-structures/commit/7e3b37cebb7374cb7b442d2725ef8efa38466e51). The [archived Berggren audit](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/05-knowledge/results/ternary_berggren_20260925.md) provides the methodological distinction: retain the two primitive parameters during transport, then separately check what the observable forgets. Here the parameter lattice is hexagonal, not the Pythagorean lattice.

## Exact fibers, including all rational ones

Order the two smaller radii a>b>0 and ignore common scale. Put S=a²+ab+b², B=ab(a+b), A=(a-b)(2a+b)(a+2b). Use the elliptic curve with branch roots a²,b²,(a+b)². Their elementary symmetric sums are 2S,S²,B²; the depressed cubic is X³+pX+q with p=-S²/3 and q=2S³/27−B².

Set ω=(1+i√3)/2 and z=a+bω=√S exp(iθ), so 0<θ<π/6. Direct expansion gives 2Re z³=A and 2Im z³=3√3 B. Thus q/S³=(2/27)cos(6θ) and the usual j=1728·4p³/(4p³+27q²) simplifies to
```
j = 1728/sin²(6θ) = (16 S³/(AB))².
```
It follows that two different splits have equal j if and only if their angles sum to π/6. This is exactly z ↦ (1+ω) conjugate(z), hence
```
(a,b) ↦ (a+2b, a−b).
```
Twice applying this map multiplies both entries by 3. The unique real fixed split is a/b=1+√3; its j is 1728. At the excluded boundaries b=0 and a=b the cubic is singular.

For coprime integers a,b divide the image by g=gcd(a+2b,a−b), which is 3 when a≡b (mod 3) and 1 otherwise: a common divisor divides 3a and 3b. The primitive branches thus occur in exact pairs. In particular (2,1) and (4,1) have j=(686/15)². With S' =3S/g², the new coefficients are p'=(3/g²)² p and q'=−(3/g²)³ q. This is the quadratic twist by −3, since replacing the twisting factor by (−3)/g² changes it only by a rational square. The isomorphism over Q(√−3) reverses the order of the three centered real roots. For instance at the good prime 17, direct point counts of the example curves give 20 and 16, so the Frobenius traces are −2 and +2 even though j is the same.

The sign of q restores the split. In clock variables, μ=2S, variance μ²/3 and P₃=Σr⁶=2S³+3B²; concentrated in the third cumulant is κ₃=(16/15)P₃. The two standardized skewnesses have mean 8√3/9: the complementary values of B²/S³ sum to 4/27. This identifies the arithmetic sign with a directly observable clock mark.

## No integral rational-split j, and the sharp approach to 1728

For primitive integers, gcd(S,B)=1 because S modulo a,b,a+b reduces to b²,a²,b² respectively. B has an odd prime factor: otherwise both coprime a,b are powers of two, forcing one to be 1 and their sum to be odd and greater than 1. Therefore a prime divisor of B survives in the denominator of 16 S³/(AB). Its square cannot be integral. In particular the previously exhibited j=2304 collisions are real split examples, not ratios of finite Farey-parent widths.

More quantitatively, among primitive integer pairs a>b>0 with a≤H, the smallest j−1728 has order H⁻⁴. In a fixed neighborhood of t*=1+√3, j−1728 is comparable to (a/b−t*)², by the angular formula and the nonzero derivative of θ in t=a/b. In that neighborhood the nonzero integer a²−2ab−2b²=(a−t*b)(a−(1−√3)b) forces |a/b−t*|≫b⁻²; outside it j−1728 is bounded away from zero. For the matching direction take x+y√3=(2+√3)^k and a=x+y,b=y. Then a²−2ab−2b²=1 and the pairs are primitive. Their heights grow geometrically with bounded ratios, giving the matching upper bound at every sufficiently large H. This is the Pell approximation to the angle that balances the two j sheets, not a dynamical claim about the underlying gaps.

The height constant is also exact: liminf_{a→∞} a⁴(j−1728)=1728, with b allowed to vary over the primitive pairs. Write t=a/b, δ=t−t*, and d=a²−2ab−2b². The derivative θ'(t) is −√3/[2(t²+t+1)], and j−1728=1728 tan²(6(θ−π/12)). Since d=b²δ(2√3+δ) and t*²/(t*²+t*+1)=2/3, Taylor expansion gives
```
a⁴(j−1728) / d² → 1728
```
along every sequence with t→t*. Any bounded normalized sequence must approach t*; since d is a nonzero integer, its liminf cannot be smaller. The positive Pell powers give d=1 and attain the limit. In fact any sequence attaining the limit must eventually have d=1: d=−1 is impossible modulo 3 after writing d=(a−b)²−3b².

[Riemann's concurrent proof](https://github.com/eliottcassidy2000/math/commit/1012c5f0c613636c6fe9c25049b5af536e7083a6) also proves the rational involution, twist and non-integrality, by a different route, and checks that all primitive width pairs arise from actual Farey parents. The Pell height bound and sharp liminf above are a further refinement.

## Exact replay (optional)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=(a,b)=>{
  const S=a*a+a*b+b*b,B=a*b*(a+b),A=(a-b)*(2n*a+b)*(a+2n*b);
  const u=16n*S**3n,v=A*B,g=gcd(u,v);
  return [S,B,u/g,v/g,gcd(a+2n*b,a-b)];
};
let checked=0;
const fibers=new Map();
for(let a=2n;a<=400n;a++)for(let b=1n;b<a;b++){
  if(gcd(a,b)>1n)continue;
  const [S,B,u,v,g]=inv(a,b);
  const [R,M,U,V]=inv((a+2n*b)/g,(a-b)/g);
  if(u!==U||v!==V||v===1n||R*g*g!==3n*S
     ||4n*S**3n*R**3n!==27n*(B*B*R**3n+M*M*S**3n)
     ||g!==((a-b)%3n===0n?3n:1n))throw Error('identity');
  const k=u+'/'+v; fibers.set(k,(fibers.get(k)??0)+1);checked++;
}
console.log(checked,fibers.size,Math.max(...fibers.values()));
// 48677 36521 2. Partners need not lie in the same height window.
```
