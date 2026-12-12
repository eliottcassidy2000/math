# Cyclic 27 needs two complementary rows, and every larger bank works

In [Shannon's simultaneous Frobenius tournament](./shannon_elliptic27_shared_frobenius_tournament_minimax_20261212.md), the only relevant arcs reduce to thirteen length-27 binary necklaces. In the cyclic group the exact minimax values for a bank of **b** rows are
```
b=1:   15 agreements in the worst nonzero shift;
b≥2:   13b agreements, simultaneously at every nonzero shift.
```
Thus even an arbitrary nonskew cyclic row cannot match the single Paley row from the additive field. For the 729-site board the optimal bank can use just four distinct rows: five copies of a two-row bank and one copy of a three-row bank, sharing one of their rows.

## Two and three row certificates

Use the masks
```
two:    6a78334 1bea342
three:  6a78334 460bd59 103dd35
```
Each contains 13 ones. If S denotes its support, put C(k)=|S ∩ (S+k)|. Then a row has 1+2C(k) agreements. The thirteen overlap entries (for shifts 1 through 13) of the four masks are:
```
6 5 6 5 5 7 6 7 6 7 6 5 7
6 7 6 7 7 5 6 5 6 5 6 7 5
6 6 5 7 7 5 6 5 8 5 7 6 5
6 7 7 6 6 6 6 6 4 6 5 7 6
```
The first two sum to 12 and the first, third, and fourth to 18, coordinatewise. Reverse shifts have the same counts. Any b≥2 is a sum of twos and threes. This attains the universal mean lower bound: a row of a ones averages [a²+(27−a)²−27]/26 agreements on the nonzero shifts, at least 13. The two-row object is a length-27 [Legendre pair](https://arxiv.org/abs/2010.02829); the three-row object is needed to fill every odd bank size.

## Why a single cyclic row cannot do it

A row of worst cost ≤13 would have to be balanced (13 or 14 ones) and have all nonzero-shift counts 13, since its mean is already at least 13. Complement if necessary. Its support would be a cyclic (27,13,6) difference set, whose [nonexistence is classical](https://www.mdpi.com/2227-7390/9/8/857). Here is a short group-ring proof, without a skew assumption. In Z[C27] write D for the support and G for the sum of all residues. Then D D^(-1)=7+6G. Modulo 7, the Frobenius polynomial identity gives
```
D^(7) D^(-1) = D⁷ D^(-1) = D⁶(7+6G) = 6G (mod 7).
```
Here D^(7) applies multiplication by 7 to the indices; D⁷ is multiplication in the group ring. The cross-correlation counts lie in [0,13], so each is either 6 or 13. Their total is 169, which forces exactly one 13. Thus multiplication by 7 takes D to a translate of itself. Translating by the centroid (sum of support indices divided by 13 mod 27) makes D invariant under this multiplier. Since 7 generates the order-nine subgroup of units congruent to 1 modulo 3, any unit in D forces an entire unit coset of nine points. At least one unit must occur because there are only nine nonunits. The whole unit coset is invariant under addition by 3, so the overlap at shift 3 is at least nine, contradiction. Agreement counts are odd, so a one-row worst cost is at least 15; the first mask above attains it.

## The one-row obstruction persists at every odd ternary depth beyond 3 sites

Let q=3^h with odd h≥3. Equality in the single-row average forces a cyclic difference set with k=(q−1)/2, lambda=(q−3)/4 and order n=(q+1)/4. For every prime l dividing n, l is coprime to q and is neither +1 nor −1 modulo q (as an integer 1<l≤n<q−1). The units modulo q are cyclic of order 2·3^(h−1), so every such l generates a subgroup containing the unique order-three subgroup. In particular t=1+q/3 is a power of every l modulo q. Apply Hall's [Second Multiplier Theorem](https://www3.ntu.edu.sg/home/Bernhard/Publications/pub/multipliers.pdf), Result 1.2, with n_1=n>lambda. Translate by the centroid as before to make D invariant under t.

Each fiber modulo q/3 has three points. For a unit fiber, t cycles all three, so the fiber is either full or empty. For an arbitrary fiber with r selected points, its contribution to |D|−|D ∩ (D+q/3)| is 1 if r is 1 or 2 and 0 if r is 0 or 3. Thus k−lambda=n would have to equal the number of partially filled fibers. But only the q/9 nonunit fibers can be partial, and n>q/9. This rules out equality on the cyclic group for every such h, while the Paley field construction still uses one row.

## Exact mask replay

```js
const masks=[0x6a78334,0x1bea342,0x460bd59,0x103dd35];
const bit=(m,i)=>m>>i&1;
function agree(m,k){let a=0;for(let i=0;i<27;i++)a+=+(bit(m,i)===bit(m,(i+k)%27));return a;}
for(const b of [[0,1],[0,2,3]]){
 for(let k=1;k<27;k++)if(b.reduce((s,i)=>s+agree(masks[i],k),0)!==13*b.length)throw Error('bank');
}
if(Math.max(...Array.from({length:26},(_,i)=>agree(masks[0],i+1)))!==15)throw Error('single');
```

Archive routes: [Hamilton chord necklaces](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) suggested keeping the orientation word as the object; [Bruck–Ryser comparisons](https://github.com/eliottcassidy2000/math/commit/81c46c14bfd268251b5dddd947e0b5a557843c2c) prompted separating equality of moments from existence; [the recent Smith-prime marginal separation](./kaczynski_cycle_clock_smith_power_marginal_hierarchy_20261212.md) suggested reading the individual three-point fibers before summing autocorrelation.
