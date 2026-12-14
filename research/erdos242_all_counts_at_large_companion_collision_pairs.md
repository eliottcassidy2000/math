# Every count above the forced floor at large companion collisions

Let d>7 and r=2d+1 be primes, and impose P≡1 mod 840 and P≡−1 mod dr on the input prime P. The two named first denominators are (P+d)/4 and X=(P+r)/4. The companion row has at least three full unordered triples, as in the [forced-core floor](https://github.com/eliottcassidy2000/math/commit/8e049ae0ff75d4875cd99f445f76dffa2fd47870).

**New range statement.** Assuming Dickson, for any finite list of pairs (U_i,W_i) with U_i≥1 and W_i≥3, there are distinct arbitrarily large, suitably selected prime pairs (d_i,2d_i+1) and infinitely many common input primes P≡1 mod 840, P≡−1 at all selected ports, with exactly U_i triples at d_i and W_i triples at 2d_i+1. This is an exact range over sufficiently large selectable ports; it does not say every count is possible at a preassigned small pair such as 11/23. The local divisor counts are unconditional. [Ramanujan's explicit smaller-pair families](https://github.com/eliottcassidy2000/math/commit/04edb03cbae05e4ba88de0a349183ecb9b4f0b2b) use a different fixed-port parameterization.

## The forced floor and the private factors

For residual r and fixed X, a centered ratio comes from a divisor of (PX)^2 divided by PX. It qualifies exactly when its residue is −1 mod r. Inversion forms pairs with no fixed point, each giving one unordered pair of remaining denominators. This is the [minus-phase full-row model](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4).

The floor follows from ratios P, 2d, X/d². The two input phases force d|X; the hard progression forces 2 and 3 in X because r≡7 mod 8 and r≡2 mod 3. A collision of the last two reciprocal pairs would give X=2d³ or X=d/2, both impossible. The ratio involving P is separate because P∤X. For P sufficiently large compared with the ports, the first denominator is strictly smaller than the other two: a positive decomposition of r/(PX) has both remaining denominators greater than PX/r.

To program additional pairs, prescribe exactly one copy each of 2, 3, d, and set
```
X = 6d · product_j q_j^e_j · T,
q_j ≡ (−1)^b_j · 2^k_j mod r,   k_j>0,
```
where the q_j and T are pairwise distinct primes, distinct from 2,3,d,P. Since 2d≡−1 mod r and X≡−1/4, the cofactor T has residue (−1)^(Σ b_j e_j)·2^(−2−Σ k_j e_j)·3^−1. Let x,w,u,v,z be the centered exponents of P,2,3,d,T (each −1,0,1), and let y_j range over [−e_j,e_j]. Choose r larger than 18·2^(4+2Σ k_j e_j), so that all bounded congruences ±2^A 3^B=1 mod r in this calculation lift to rational equality: clear denominators; the sum or difference of the two positive integers has magnitude < r. Unique factorization then separates the 2- and 3-coordinates. The exact conditions are
```
u = z,
v = w − 2z + sum_j k_j (y_j−e_j z),
x + v + sum_j b_j (y_j+e_j z) odd.
```
For z=1, v≥−1 forces w=1 and every y_j=e_j; the sign then forces x=0. The reverse case z=−1 makes exactly one reciprocal pair together with it. For z=0 put t=Σ k_j y_j, so v=w+t. All-zero private exponents give four oriented configurations, hence two more pairs. For each nonzero pair {y,−y}, there are these exact additional contributions:
- t=0 with Σ b_j y_j even: four pairs.
- |t|=1: three pairs, regardless of the b_j.
- |t|=2: one pair when Σ b_j y_j is even, two when it is odd.
- |t|>2: none.

Write the desired companion count W=3+4m+j, 0≤j≤3. Take two private primes both with k=5, b=0, exponent m (omit both if m=0). When j=0 take no more. Their central diagonal y_1+y_2=0 gives m nonzero reciprocal private pairs at t=0. For j>0 add one exponent-one prime with k=10m+2 when j=1,2, and k=10m+1 when j=3; set b=1 only when j=2. On its +1 slice the constraint |t|≤2 forces y_1=y_2=−m. Its −1 slice is the mirror. Thus there is exactly one additional private pair contributing j, so the full companion count is W.

For the direct port d choose its row denominator Y=3a^f λ^e S with a≡1 and λ≡−1 mod d, with prime cofactor S and exactly one forced 3. In the centered equation the cofactor contributes 3^−1·2^−2 times a sign. Once d is large enough the two coordinates force the cofactor exponent and the 3 exponent to be zero. The remaining sign equation is the one in the [direct minus-phase theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4): the core is (3e+2)/2 for e even and (3e+1)/2 for e odd. This hits exactly the positive integers not divisible by three. Select the target power of two via e and its odd multiplier via 2f+1, independently of W.

## Common prime inputs, conditionally

For k paired ports, choose the d_i together in one sufficiently large dyadic interval, all 3 mod 8 and 2 mod 9 and 1 modulo the other odd primes up to max(7,2k+1). Dickson supplies such prime pairs: let the d_i be distinct fixed shifts of a progression variable, with shifts multiples of the full fixed modulus, and require each d_i and 2d_i+1 prime. The frozen primes see units, and every other prime exceeds the number of forms. The fixed shifts ensure the pairs have comparable size.

Now take P≡1 mod 5040 and at the additionally frozen small primes, and P≡−1 modulo all d_i and r_i. Both rows have exactly one factor 3; the direct row is odd and the companion has exactly one factor 2. In the companion choose the next digit modulo d_i² to force exactly one factor d_i. No other row picks up a selected port factor: the direct numerators d_j−1 are smaller than all r_i, and smaller than twice every d_i, with even parity; the companion numerators r_j−1=2d_j only vanish at their own d_j. Dirichlet supplies distinct private primes larger than the largest port in the required classes. Prescribe each exact valuation via the next digit; at any different row the offset difference is a nonzero unit modulo that private prime. The resulting forms P and the 2k normalized cofactors form an admissible tuple ([Dickson's prime-tuples condition](https://www.ford126.web.illinois.edu/wwwpapers/phi_non_div_q.pdf)): at every frozen prime all forms are units, and any other prime exceeds 2k+1. Thus Dickson produces infinitely many common inputs. No claim is made about their least successful residual or other rows.

## Exact replay and an unconditional seed

At d=7211, r=14423, P=3751849422721 the direct and companion counts are (1,3). The code checks both by centered residues and checks the formal programming for W=3…42.

```js
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function count(r,F){
 let hits=0;
 function go(i,g){if(i===F.length){hits+=g===r-1;return;}
  const [q,e]=F[i],u=q%r;let w=1;while(w*u%r!==1)w++;
  for(let j=0;j<e;j++)g=g*w%r;
  for(let j=-e;j<=e;j++){go(i+1,g);g=g*u%r;}
 }go(0,1);return hits/2;
}
const d=7211,r=14423,P=3751849422721,T=21678971;
if(![d,r,P,T,43,21179,343313].every(prime)||P%840!==1||P%(d*r)!==d*r-1||
 (P+r)/4!==6*d*T||(P+d)/4!==3*43*21179*343313)throw Error("seed");
if(count(d,[[P,1],[3,1],[43,1],[21179,1],[343313,1]])!==1||
 count(r,[[P,1],[2,1],[3,1],[d,1],[T,1]])!==3)throw Error("actual counts");
for(let W=3;W<=42;W++){
 const m=Math.floor((W-3)/4),j=(W-3)%4,F=m?[[5,m,0],[5,m,0]]:[];
 if(j)F.push([10*m+(j===3?1:2),1,Number(j===2)]);
 let hits=0;
 const S=F.reduce((s,[k,e])=>s+k*e,0),E=F.reduce((s,[,e,b])=>s+b*e,0);
 function visit(i,t,b){
  if(i<F.length){const [k,e,c]=F[i];for(let y=-e;y<=e;y++)visit(i+1,t+k*y,b+c*y);return;}
  for(let z=-1;z<=1;z++)for(let w=-1;w<=1;w++){
   const v=w-2*z+t-S*z;if(Math.abs(v)>1)continue;
   for(let x=-1;x<=1;x++)if((x+v+b+E*z)&1)hits++;
  }
 }
 visit(0,0,0);if(hits!==2*W)throw Error("formal count "+W);
}
```
