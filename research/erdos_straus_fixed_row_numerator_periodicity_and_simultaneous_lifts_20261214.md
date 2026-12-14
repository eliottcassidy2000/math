# The fixed Type II row has a numerator period and synchronized prime-power lifts

For a fixed row Y, call it attainable at numerator m≥4 if infinitely many primes in the prescribed +1 prefix have their first Type II hit at Y. The numerator classification has an exact period from **ordinary predecessor distances**, and the rows attainable for **every** numerator are precisely
```
Y = 1, 2, 3, 4, 6.
```
Any attainable (m,Y), with a chosen primitive terminal witness, also lifts to infinitely many different numerators at that same row; any finite group along that lift can share **the same input prime p** and the same primitive ratio. This is a finite-prefix result, not a proof of [Erdős–Straus](https://conjectures.io/problems/erdos242-erdos-242) at numerator four.

## 1. The whole shared factor comes from ordinary distances

Set D=mY−1, L_m=lcm(mv−1:1≤v<Y), and M=lcm(1,...,Y−1), with empty lcm 1. For each v<Y,
```
gcd(D,mv−1)=gcd(D,Y−v),
```
since mv−1≡−m(Y−v) mod D and gcd(m,D)=1. Taking the maximum at every prime over the preceding rows yields
```
gcd(D,L_m)=gcd(D,M).
```
This works for all terminal moduli and specializes to [Weil's exact small-base overlap](https://github.com/eliottcassidy2000/math/blob/88ebf952d212af648cfd3269ce0d3d0475d01cf9/research/erdos_straus_small_base_exact_fresh_overlap_and_odd_power_families_20261214.md). Keep U, the greatest divisor of M coprime to Y. Then g=gcd(D,U), so the [exact terminal test](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md)—whether g divides a+c for some positive coprime a,c with ac|Y—depends only on m mod U. This is a period, not necessarily the least one. In particular m≡0 mod U always works using (1,1). All attainable numerator classes have a well-defined positive rational density in m for each fixed Y; this is not the previously studied density over input primes p at a single fixed numerator.

## 2. Exactly five rows work for every numerator

The unit class m≡Y⁻¹ mod U attains the worst overlap U. Since every other g divides U, uniform success is equivalent to one admissible pair with U|a+c. The following pairs work:
```
Y:       1       2       3       4       6
U:       1       1       2       3       5
(a,c): (1,1)   (1,1)   (1,1)   (1,2)   (2,3)
```
For Y=5 the coprime part U of lcm(1,2,3,4) is 12>Y+1. For every Y≥7, U contains Y−1, and another coprime-to-Y predecessor v strictly between (Y−1)/2 and Y−1: take Y−2 for odd Y; Y/2+1 for Y divisible by four; or Y/2+2 for Y≡2 mod4. In the even cases the relevant gcd reduces to gcd(2,v) or gcd(4,v). Such a v is not a divisor of Y−1, so U is a proper multiple of Y−1 and is at least 2(Y−1)>Y+1. Yet any admissible a,c have a+c≤ac+1≤Y+1. Thus m≡Y⁻¹ mod U fails there. This rules out universal **numerator** compatibility for larger rows, not universal Type II representability by some row.

## 3. Lift a terminal witness while keeping the entire shared factor

From any compatible seed D=mY−1 choose a fresh prime power q^e||D, so e>b=v_q(M); one exists since g=D would make a+c≤Y+1<D impossible. Put s=D/q^e. Let T be the multiplicative order of q mod Y (use T=1 for Y=1). For every j≥0 set
```
D_j = D q^(jT),     m_j=(D_j+1)/Y.
```
The numerators are integers, since q^T=1 mod Y. By the distance identity all g_j=gcd(D_j,M) equal the original g: other prime exponents in D are unchanged, and q was already above the prefix layer b. Thus the original coprime pair a,c works for every j. This lifts **any** successful row, not only the previously exhibited odd exponents at q=3 and 5. For example q=7,Y=10,(a,c)=(2,5) works for e≡2 mod4, yielding unbounded **even** exponents as the numerator varies. Other explicit lifts are q=11,Y=18,(2,9),e≡3 mod6 and q=17,Y=66,(6,11),e≡5 mod10. These claims do not assert unbounded exponent for any fixed m.

### Simultaneous actual primes

For a finite group of indices j, let D_* be its largest terminal modulus and L_j the earlier row lcm at m_j. For a prime ℓ≠q the valuation in D_* is unchanged from D_j. For q, each earlier row has
```
v_q(m_j v−1)=v_q(Y−v)≤b<e+jT
```
by congruence modulo q^(e+jT). Also every m_j is coprime to D_* because D_j and D_* have the same prime support. It follows that
```
gcd(D_*, lcm_j(m_j L_j)) = g.
```
The single terminal class p≡−a/c mod D_* is well-defined and reduced, since ac|Y and gcd(Y,D_*)=1. It is compatible with p≡1 mod lcm_j(m_j L_j) because g|a+c. Dirichlet supplies infinitely many actual primes in this class. For each sufficiently large such prime, put S_j=(a+pc)/D_j, x_j=(Y/c)S_j and w_j=(Y/a)S_j. These are the [positive Type II witnesses](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md); w_j≥Y for large p. The same p therefore has first row Y at each of the finitely many prescribed numerators. No single prime is asserted to support the whole infinite family.

## Archive and atlas choices

The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) raised the question of which information still matters across an altered prefix. Here it is precisely the predecessor-distance lcm's coprime part.

- [June's committed denominator wall](https://github.com/eliottcassidy2000/math/blob/384df567b719edfd3383c9737a951f21f4c60c8a/07-reflections/lrc14-three-mode-composition-denominator-wall-codex-s114.md) had a different LRC application of the ordinary lcm; its composite opening motivated keeping every prime-power layer, not just first appearances of primes.
- [October frozen graceful tails](https://github.com/eliottcassidy2000/math/blob/c4f10435c2a269b569ad0811b799795369a1b9dc/05-knowledge/results/graceful_factorial_fibers_20261019/GRACEFUL_FACTORIAL_FIBERS.md) keep the physical attachment identity through varying completions. Here the fixed primitive pair survives a family of different numerators; equal row index alone would not give a common terminal congruence.
- [October tetrahedral sphere pencil](https://github.com/eliottcassidy2000/math/blob/04f449d74770f8cece0b27fa206a658ab9b53b96/01-canon/theorems/THM-4742-the-seven-point-sphere-claim-two-spheres-through-a-common-circle-and-a-sum-of-squares-defect.md) separates the shared exact incidence from a surviving defect. The modular analog here is that adding a new q layer does not change the already shared boundary gcd; the new layer, not the shared one, is free to vary.

## Exact replay

19,700 overlap comparisons for m=4 through 200 and Y≤100, predecessor obstruction checks through Y=1000, and 50 lifted configurations plus their common-modulus CRT checks. Primality of actual p in the CRT classes is supplied by Dirichlet, not simulated here.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const U=(M,Y)=>{for(let d=gcd(M,Y);d>1n;d=gcd(M,Y))M/=d;return M;};
let overlaps=0,rows=0,lifts=0,joint=0,M=1n,universal=[];
const Fs=Array.from({length:197},(_,i)=>BigInt(i+4)), L=Fs.map(()=>1n);
for(let y=1n;y<=1000n;y++){
 const u=U(M,y);
 if(u<=y+1n)universal.push(Number(y));
 if(y>=7n){
  const v=y%2n?y-2n:y%4n===0n?y/2n+1n:y/2n+2n;
  if(gcd(v,y)!==1n||v>=y-1n||v<= (y-1n)/2n||u%lcm(v,y-1n)!==0n)throw Error([y,v]);
 }
 rows++;
 if(y<=100n)for(let i=0;i<Fs.length;i++){
  const D=Fs[i]*y-1n;
  if(gcd(D,L[i])!==gcd(D,M))throw Error([Fs[i],y]);
  L[i]=lcm(L[i],D);overlaps++;
 }
 M=lcm(M,y);
}
for(const [q,y,a,c,first,step] of [[3n,4n,1n,2n,3n,2n],[5n,6n,2n,3n,3n,2n],[7n,10n,2n,5n,2n,4n],[11n,18n,2n,9n,3n,6n],[17n,66n,6n,11n,5n,10n]]){
 let M=1n;for(let v=1n;v<y;v++)M=lcm(M,v);
 const Dmax=q**(first+9n*step),gmax=gcd(Dmax,M);
 for(let i=0n;i<10n;i++){
  const D=q**(first+i*step),m=(D+1n)/y;
  if(m<4n||m*y!==D+1n||(a+c)%gcd(D,M)||y%(a*c)||gcd(a,c)!==1n)throw Error([q,m,y]);
  let L=1n;for(let v=1n;v<y;v++)L=lcm(L,m*v-1n);
  if(gcd(Dmax,m*L)!==gmax)throw Error('joint compatibility');
  lifts++;joint++;
 }
}
console.log({overlaps,rows,lifts,joint,universal});
```
