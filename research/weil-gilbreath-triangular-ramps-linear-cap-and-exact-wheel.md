# Triangular Gilbreath ramps need only a linear cap

[Shannon's two-ramp family](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) has depth n=2^(s+1)−1, ramps L=2^s−1 and R=2^s−2, and center H,H−1,H. It reaches H−2 with smaller endpoint distance (n−3)/2 for H>2L. Rather than choosing H divisible by the entire wheel, one may take **H=n+o(n)**. More precisely, for s≥3 and any H>2L, the following conditions are necessary and sufficient for all-prime admissibility:

* H has one of the listed residues at each small prime.
* No prime p with 17≤p≤n and p≡3 (mod 4) divides 12H−5.

| p | Allowed residues of H |
|---|---|
| 3 | 0,2 |
| 5 | 0,4 |
| 7 | 0,4,6 |
| 11 | 0,1,3,4,6,7,8,9,10 |
| 13 | 0,1,2,3,4,5,6,7,8,10,11,12 |

This is a criterion for the offset tuple, not actual consecutive-prime realization. For each fixed depth, the exact natural density over caps is (1296/15015) times the product of (1−1/p) over the primes in the second bullet, by CRT.

## The only large-prime obstruction is a vanishing shift

Anchor at the position before the first H. The two sets of full-gap offsets are −j(j+1) for 0≤j≤L and 6H−2+j(j+1) for 0≤j≤R. The two inner offsets are 2H and 4H−2. To omit a residue y it suffices for 1−4y and 9+4y−24H to be nonzero nonsquares, and for y to avoid those two inner offsets. The two arguments sum to A=10−24H.

For A≠0, expand the character indicators on a≠0,A to see that the number of nonzero nonsquare pairs summing to A is (p−2+2χ(A)−χ(−1))/4. For p≥17 it is at least three. Each pair fixes a unique y, so excluding the two inner offsets still leaves a missing residue. If A=0 and p≡1 mod 4, a nonsquare and its negative both work, giving (p−1)/2 choices before excluding the two inner offsets. These sufficient arguments hold for any ramp lengths.

If A=0 and p≡3 mod 4, any residue y has one square (allowing zero) among the two opposite discriminants. For p≤n−2 both ramp ranges realize **every** square discriminant, so the offset set covers every class. The other possible odd prime p≤n+2 with p≡3 mod 4 is p=n. There the left ramp still realizes all squares; the right ramp misses only its zero discriminant, already covered on the left. The possible prime n+2 is 1 mod 4 and hence never adds this obstruction. In this dyadic family n+2 can be prime only when s+1 is a power of two, so even a Fermat-prime endpoint is harmless in this test. The prime 2 and primes larger than n+2 are automatic by parity and cardinality respectively. For n≥15 both ramp ranges realize all squares modulo every prime in the small table, so its direct counts give necessities as well as sufficiencies.

## Linear caps from a fixed progression

Take H=15015t and choose P=36036t−1 prime. Then 12H−5=5P, and the small table permits H=0 in all five columns. Choose P just above (12/5)(n−1)−1 in the fixed reduced progression −1 mod 36036. The [prime number theorem in arithmetic progressions](https://doi.org/10.1112/S0010437X12000802) makes the least such P asymptotic to (12/5)n. In particular P>n+2 for large n, so it does not obstruct the wheel, and the selected H is n+o(n). No prime-tuple conjecture is used for this admissibility result. The same large-prime sufficiency works for the [non-dyadic ramp chart](https://github.com/eliottcassidy2000/abstract-structures/blob/8263bef3554570ab7a55f8b71ec2331e8f160265/abstract-concepts/gilbreath-triangular-ramp-exact-all-depth-endpoint-scores.md): taking H above twice the larger arm and P>n+2 gives H=O(n).

## Exact replay

```js
const mod=(x,p)=>((x%p)+p)%p;
const prime=x=>{for(let i=2;i*i<=x;i++)if(x%i===0)return false;return x>1};
const ps=[3,5,7,11,13];
const tab=[[0,2],[0,4],[0,4,6],[0,1,3,4,6,7,8,9,10],[0,1,2,3,4,5,6,7,8,10,11,12]];
let checks=0;
for(let s=3;s<=8;s++){
 const L=2**s-1,R=L-1,n=2*L+1;
 for(let H=n;H<n+256;H++)for(let p=3;p<=n+2;p+=2){
  if(!prime(p))continue;
  const C=new Set([mod(2*H,p),mod(4*H-2,p)]);
  for(let j=0;j<=L;j++)C.add(mod(-j*(j+1),p));
  for(let j=0;j<=R;j++)C.add(mod(6*H-2+j*(j+1),p));
  const good=p<=13?tab[ps.indexOf(p)].includes(H%p):
    p%4!==3||(12*H-5)%p!==0;
  if((C.size<p)!==good)throw Error([n,H,p]);
  checks++;
 }
}
if(checks!==54528)throw Error("coverage");
```

Connections: the [Collatz first-hit endpoint law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) motivates treating the endpoint of a local range separately rather than dropping it in an aggregate count; the [Rule 172 residue correction](https://github.com/eliottcassidy2000/abstract-structures/blob/6c1eb1626cace6519f44d3e0924cf728e644ddfa/abstract-concepts/dominant-tile-versus-orbit-weight.md) separates a finite exceptional table from unbounded size; the [wheel two-loss audit](https://github.com/eliottcassidy2000/math/blob/a6315ec8d251d4f09f82b5c417dc8c822344fd55/research/weil-gilbreath-two-loss-all-prime-wheel-depth-eleven.md) keeps the same cap parameter across the flanks. The new step here is the exact vanishing-shift criterion, not an assumption that two marginal square distributions are independent.
