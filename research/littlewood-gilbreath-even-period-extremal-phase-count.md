# Counting extremal wheel phases at every even parity-balanced period

For a parity-balanced tape of even period L=2m>=4, the [half-period phase law](https://github.com/eliottcassidy2000/math/blob/50d0a746fe4e2c0e98d1fae0686328eb2099e26b/research/riemann-gilbreath-periodic-plateau-parity-half-period-next-prime.md) gives a sharp local ceiling (L−1)p−L half-gaps in the full parity-balanced model at a prime p not dividing the fixed advance. The [four-gap phase count](https://github.com/eliottcassidy2000/math/blob/6cce80ce9601d670cececb0aef21400c4e28b53b/research/littlewood-gilbreath-positive-four-gap-phase-distribution.md) extends near the top to every even L.

Fix the nonzero advance modulo p and anchor the phase-zero hit at 0. For each k>=0 with p>2(m−1)(k+1), the number of distinct phase configurations with deficit exactly 2k from the ceiling is
```
L binom(k+L−3,L−3).
```
Odd deficits in this extreme range are impossible, and the count within 2k is L binom(k+L−2,L−2). The full finite residue space has size p^(L−2), so exactly L phases are extremal for p> L−2. These are counts in the broader parity-balanced model, not sharpness for high plateaux at every period.

## Two lists of residue lifts

The forbidden clock has one hit in each class mod L and signed difference of odd and even sums congruent to mp modulo Lp. This is also sufficient for realization at the fixed advance modulo p, by solving for the endpoint offsets and balancing the two half-gap sums as in the linked phase law. With f_0=0 there are L−2 unconstrained p-valued choices, since the final odd hit is fixed by that relation.

A configuration at deficit at most 2k has occupied span W<=p+2(m−1)+2k<2p. Its largest gap is therefore unique. Cut there and lift to an interval [0,W]. The odd-minus-even sum has absolute value mp, since the interval bound from the half-period law puts it between −mp−2mk and mp+2mk, strictly inside (−3mp,3mp). Call the side with smaller sum 'low' and the other 'high'. Put the low positions in increasing order and the high positions in decreasing order:
```
E_i = 2i + 2 e_i + σ,       O_i = W−2i−2 o_i−τ       (0<=i<m).
```
Here σ,τ are the parity-adjustment residues in {0,1} needed at the two ends, and each e or o list is nonnegative and nondecreasing. The signed sum equality first gives total slack σ+τ+2Σ(e_i+o_i)/m=W−p−2(m−1). More concretely, even before knowing σ,τ, the maximum of the low positions minus the minimum of the high positions is at most
```
4(m−1)−W+σ+τ+2Σ(e_i+o_i) <= 2(m−1)(k+1)−p < 0.
```
The inequality follows by substituting the previous equality and using m>=2 and W<=p+2(m−1)+2k. Hence the two shores are separated. The actual first and last hits belong to their respective shores, so σ=τ=0, W is odd, and W=p+2(m−1)+2j for an integer j with 0<=j<=k. Now Σ(e_i+o_i)=mj.

After rotating labels so the first hit has label zero, the low set consists of even positions and contains 0. The high set contains W. The positions on each shore must occupy distinct classes mod L, so after dividing the low positions by two (or halving the distances of high positions from W), each is a set of one representative per class mod m containing zero. Write the other representatives as r+m v_r, r=1,…,m−1, v_r>=0. Their sorted sum above the baseline 0+⋯+(m−1) is mΣv_r. Thus the two shores together spend exactly j units among their L−2 nonnegative registers. Conversely the separation bound ensures every such choice produces separated shores, and its unique large gap gives the claimed deficit. Stars and bars counts these canonical clocks; the L possibilities for the original phase of the first hit give the prefactor. Uniqueness of the large gap makes this phase rotation free.

```js
const mod=(a,b)=>(a%b+b)%b;
function run(L,p){
 const m=L/2,best=(L-1)*p-L,hist=new Map(),f=Array(L).fill(0);
 function go(i,D){
  if(i===L-1){
   f[i]=mod(m*p-D,L*p);if(f[i]%L!==i)throw Error('class');
   const s=[...f].sort((a,b)=>a-b),g=Math.max(...s.map((x,j)=>(s[j+1]??L*p)-x))-2;
   hist.set(best-g,(hist.get(best-g)??0)+1);return;
  }
  for(let j=0;j<p;j++){f[i]=i+L*j;go(i+1,D+(i%2?1:-1)*f[i]);}
 }
 go(1,0);
 function choose(a,b){let z=1;for(let i=1;i<=b;i++)z=z*(a-i+1)/i;return z;}
 for(let k=0;p>2*(m-1)*(k+1);k++){
  const want=L*choose(k+L-3,L-3);
  if(hist.get(2*k)!==want||hist.has(2*k+1))throw Error([L,p,k,want,hist.get(2*k)]);
 }
}
for(const [L,p] of [[4,3],[4,11],[4,31],[6,5],[6,7],[6,11],[6,13],[8,7],[8,11]])run(L,p);

```

The same proof explains why increasing the allowed deficit by two adds a new lattice layer rather than an independent possible rotation at every prime. No consecutive-prime realization is claimed.
