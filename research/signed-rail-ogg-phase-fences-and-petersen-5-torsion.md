# Signed rail phase fences at the Ogg primes and the 5-torsion normalization trap

The [signed-idempotent wall](fermat-signed-idempotent-squareclass-and-rail-packet-sieve.md) uses 2h modulo the odd part of h²−1, not a global sign on ±2. This note asks for the exact local restriction when **every rung** of a fixed-sign rail is checked. It separates that restriction from the 45-dimensional cut and from the [old 9/4 operator product](../05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md).

## The phase fence is an explicit cyclic union

Let h_i=(3/4)^i h_0 for i=0,…,L−1, with all h_i positive integers on the already marked rail. At odd p∤6 put λ=3/4 mod p, d=ord_p λ, and D_p={σ∈{1,−1}: 2σ is a nonsquare mod p}. Failure of the local p-neighbor wall occurs exactly for the initial residues in
```
union_(σ in D_p) {σ λ^(-i) : 0≤i<L}.
```
Indeed p occurs in the odd part of h_i²−1 iff h_i≡σ, and there the twisted 2h_i wall has sign 2σ. The square criterion does not change at any higher p-power of that neighbor because the radicand is a unit and Hensel lifts its two roots. Zero initial residue is always safe for this prime. For one bad sign the union has min(L,d) points; for two it has min(2L,d) if d is even and 2min(L,d) if d is odd. This follows because in the even case the two marks are half a cycle apart, whereas in the odd case their cosets are disjoint. At p=3, the first rung only excludes h_0=1 mod 3, and every later rung is zero mod 3.

For the odd members other than 3 of the [Ogg prime list](https://arxiv.org/pdf/1411.5354#page=1), the exact count concerns **nonzero** initial phases:
 
| p | cycle d | forbidden signs | survivors at 2 rungs | survivors at d rungs | first L forcing p∣h₀ |
|---|---:|---|---:|---:|---:|
| 5 | 4 | +− | 0 | 0 | 2 |
| 7 | 2 | − | 4 | 4 | none |
| 11 | 5 | + | 8 | 5 | none |
| 13 | 6 | +− | 8 | 6 | none |
| 17 | 16 | neither | 16 | 16 | none |
| 19 | 18 | + | 16 | 0 | 18 |
| 23 | 11 | − | 20 | 11 | none |
| 29 | 28 | +− | 24 | 0 | 14 |
| 31 | 30 | − | 28 | 0 | 30 |
| 41 | 40 | neither | 40 | 40 | none |
| 47 | 23 | − | 44 | 23 | none |
| 59 | 29 | + | 56 | 29 | none |
| 71 | 5 | − | 68 | 65 | none |

In particular **two adjacent locally valid rungs force 5∣h₀**, not just the old dyadic integrality budget. The next forced Ogg primes are 29 at 14 rungs, 19 at 18, and 31 at 30. On this finite prime bank these are exact, independent restrictions by CRT; they are not a proof that an integral rail survives all primes or solves the full square equation. Mod 7 two rungs instead exclude just ±1: the local mixed-sign witness h=8 has a valid twisted wall at that rung, but h'=6 fails at 7 (and 5). Thus the local repair at 21 cannot be iterated even once in this example.

## An actual projective 5-torsion bridge, and where 9/4 loses it

The [archived Petersen dictionary](../05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md) identifies its fifteen cards with unordered pairs of eigenlines in E[5], using A₅=PSL₂(F₅). On the two-coordinate projective register, the rail multiplier acts as diag(3/4,1). Mod 5 this is x↦2x of order four in PGL₂(F₅), and its square is x↦−x. The square is in PSL₂(F₅) and selects the card with eigenline pair {0,∞}. Conjugating the framing selects the other cards. This is an exact operator on a framed geometric 5-torsion space; it need not be a curve endomorphism or any particular Frobenius.

The normalization 9/4 is **not** the same operator as two physical 3/4 steps. On the 45-torsion cyclic register C₉×C₅, both two-step multipliers kill C₉, but they act differently on C₅:
```
(3/4)^2 = 9/16 ≡ 9  mod 45 : (zero, −1)
             9/4 ≡ 36 mod 45 : (zero, +1).
```
Thus only the physical two-step operator keeps the Petersen involution. The 5-adic depth also reverses: 9/16+1=25/16 while 9/4−1=5/4. The first operator stays an involution mod 25 and first departs from it mod 125; the second is already nonidentity mod 25. In detail their orders mod 5^e are 2·5^max(0,e−2) and 5^max(0,e−1), respectively, by the elementary odd-prime lifting formula, or by expanding the 5th powers of a unit congruent to 1. This separates an actual signed prime-power effect from the rational width 45 of the cut. It neither identifies the cut's representation with this cyclic register nor labels the Petersen cards equivariantly by Ogg primes.

Finite replay of the prime rows:
```js
const P=[5,7,11,13,17,19,23,29,31,41,47,59,71];
const expected=[2,0,0,0,0,18,0,14,30,0,0,0,0];
for(let k=0;k<P.length;k++){
 const p=P[k],l=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===3%p);
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 let z=l,d=1;while(z!==1){z=z*l%p;d++;}
 const phases=new Set(Array.from({length:p-1},(_,i)=>i+1));
 let f=0;
 for(let j=0,jmul=1;j<d;j++,jmul=jmul*l%p){
  for(const h of phases){const y=h*jmul%p;if((y===1||y===p-1)&&!sq.has(2*y%p))phases.delete(h);}
  if(!phases.size){f=j+1;break;}
 }
 if(f!==expected[k])throw [p,f];
}
```
