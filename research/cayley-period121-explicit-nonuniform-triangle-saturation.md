# Explicit bounded-baseline unequal-sheet triangle saturation on the period-121 carrier

26 December 2026. The [weighted-balance classification](https://github.com/eliottcassidy2000/each-problem/blob/b66b54086259eb7c0940e0613c889179a24eba90/tournaments/repeated-step-weighted-balance-and-saturation-residue.md) gives existence after an unspecified sufficiently large baseline. Here is a finite, constructive bound for an entire class of nonuniform shapes: **baseline at least nine times the positive mass of a single-coset perturbation suffices.** For the simplest +1/-1 pair, the exact bank works already at baseline 9. Baselines 3 and 6 are not settled by this result.

## 1. Carrier and shape

Let k=55*3^r, r>=0, n=(2^k+1)/3^(r+1), a_j=(-2)^j mod n. Since -2 has order 55 mod 121, 121 divides n. The largest-gap argument from the [odd-prime repeated-step construction](https://github.com/eliottcassidy2000/each-problem/commit/2b81bface4c02cd297c4014c977021bd38d63420) applies at every such k: 3*2^(k-ceil(k/3))<n, and any proper divisor of k is at most k/3. Hence the step order is k, the graph is oriented, and every directed triangle has successive step types j,j,j+1, up to rotation. Its named face starting at x is (x,x+a_j,x+2a_j).

On Z/121 choose integer u supported on ONE residue class modulo 11, with sum u=0. Let K=sum max(u(x),0), and set the positive fiber weight t(x)=T+u(x mod 121). Assume T is a positive multiple of 3 and T>=9K. The projected step subgroup H=<-2> in (Z/121)^* has size 55 and consists of every lift of five residues modulo 11. Since each mod-11 row sum of t is 11T, the sum of its outgoing neighbor weights and incoming neighbor weights is the same, namely (k/55)*55T. All step shifts are units, so u(x)u(x+a_j)=0. The coarse capacities are therefore exactly
```
b_j(x)=T^2+T[u(x)+u(x+a_j)].
```
This last linearity is special to one mod-11 coset; it need not hold for several.

## 2. Periodic coefficient equation

It is sufficient to find a nonnegative integer face multiplicity X_j(x), periodic mod 55 in j and mod 121 in x, satisfying
```
X_j(x)+X_j(x-a_j)+X_(j-1)(x+a_j)=b_j(x).
```
The three terms are exactly the three literal repeated-step faces incident with that directed edge, retaining the distinct type names on the large carrier. Repeating the finite bank gives all nk equations. The [nonuniform cycle detachment theorem](https://github.com/eliottcassidy2000/each-problem/commit/47d79ac1a8d80730fa86b2773bdc12db8b90c60e) then provides a physical edge-disjoint triangle partition, not just a signed or fractional type solution. Thus the labeled triangle reversal distance of any corresponding completion/comparison pair is exactly one third of its differing arc count.

For the elementary u=delta_0-delta_11, use two linear coefficient banks F and G (not face counts by themselves). Each satisfies the same equation with right sides u(x)+u(x+a_j) and 9[u(x)+u(x+a_j)], respectively. At phase j one can propagate backwards by
```
F_(j-1)(y)=u(y-a_j)+u(y)-F_j(y-a_j)-F_j(y-2a_j).
```
The bank F is initialized to zero at j=53 and closes after 55 steps, with range [-7,7]. The bank G uses the same recurrence with the two u terms multiplied by 9, initialized at j=54 by the exact 121-entry vector in the replay. It closes, has range [-24,24], sums to zero on every phase, and X=27+G satisfies all 6655 capacity equations at T=9, with range [3,51], exactly 179685 coarse face copies per period cell. These bounds are from the complete finite integer replay, not a numerical optimization claim.

## 3. Explicit uniform bound for arbitrary one-coset shape

Decompose u into K signed elementary transfers delta_b-delta_c (same mod-11 class). Every such pair is a translate and multiplier by a power of -2 of the elementary pair, possibly with sign reversed: the reduction of H mod 11 is a subgroup of order five, and its negatives cover all ten nonzero residues. The multiplier rotates j and translates/scales the named x coordinate, preserving the face equation. Use the corresponding transformed F_i,G_i, with the same symmetric bounds.

Write T=9q+3s, 0<=s<=2. By T>=9K, q>=K. Set
```
X_j(x)=T^2/3 + sum_(i=1)^K (q G_i,j(x)+3s F_i,j(x)).
```
Each term is integral, and its edge sum is the required T times the elementary linear capacity perturbation. The constant contribution is T^2. Moreover
```
X_j(x)>=T^2/3-K(24q+21s)
       >=27q^2+18qs+3s^2-q(24q+21s)
       =3q^2-3qs+3s^2 >=0.
```
Consequently every such shape physically saturates at **every multiple of three T>=9K**, including arbitrarily many distinct sites and arbitrarily long k towers. K=0 is the uniform case. No assertion of optimality of 9 is made. For k=165 the two-perturbed period pattern has weights 8,9,10; this is an actual nonconstant fiber-size saturation, not an equal-size detachment disguised by relabeling.

## 4. Exact replay (standalone JavaScript)

```js
const m=121,k=55,u=Array(m).fill(0);u[0]=1;u[11]=-1;
const mod=x=>(x%m+m)%m;
const a=[1];for(let i=1;i<k;i++)a.push(mod(-2*a[i-1]));
if(new Set(a).size!==55||mod(-2*a[k-1])!==1)throw Error("order");
const g=[0,0,-3,-2,3,2,0,-2,-3,2,3,0,0,6,-2,-6,2,0,-2,-3,-7,-6,-9,-9,-12,-11,-6,-7,0,7,6,2,3,9,9,15,16,12,11,9,7,6,11,12,9,9,6,7,12,11,9,7,6,2,3,0,0,-3,-2,-6,-7,0,-2,-3,2,-6,0,0,6,-2,3,2,0,7,6,2,3,0,0,-3,-2,-6,-7,-9,-11,-12,-7,-6,-9,-9,-12,-11,-6,-7,-9,-11,-12,-16,-15,-9,-9,-3,-2,-6,-7,0,7,6,11,12,9,9,6,7,3,2,0,-2,6,2,-6];
function build(start,initial,scale){
 let f=initial.slice(),rows=Array(k);rows[start]=f;
 for(let l=0;l<k;l++){
  let j=(start-l+k)%k,h=a[j];
  f=Array.from({length:m},(_,y)=>scale*(u[mod(y-h)]+u[y])-f[mod(y-h)]-f[mod(y-2*h)]);
  if(l<k-1)rows[(j+k-1)%k]=f;
 }
 if(f.some((v,i)=>v!==initial[i]))throw Error("closure");
 let checks=0;
 for(let j=0;j<k;j++)for(let x=0;x<m;x++){
  let h=a[j];
  if(rows[j][x]+rows[j][mod(x-h)]+rows[(j+k-1)%k][mod(x+h)]!==scale*(u[x]+u[mod(x+h)]))throw Error("capacity");
  checks++;
 }
 if(rows.some(row=>row.reduce((s,v)=>s+v,0)))throw Error("mean");
 return {rows,checks,min:Math.min(...rows.flat()),max:Math.max(...rows.flat())};
}
const F=build(53,Array(m).fill(0),1),G=build(54,g,9);
if(F.min!==-7||F.max!==7||G.min!==-24||G.max!==24)throw Error("range");
let X=G.rows.map(row=>row.map(v=>27+v)), count=0;
for(let j=0;j<k;j++)for(let x=0;x<m;x++){
 let h=a[j];
 if(X[j][x]+X[j][mod(x-h)]+X[(j+k-1)%k][mod(x+h)]!==(9+u[x])*(9+u[mod(x+h)]))throw Error("product");
 count+=X[j][x];
}
if(count!==179685)throw Error("count");
console.log(F.checks,G.checks,count,Math.min(...X.flat()),Math.max(...X.flat()));
```

## 5. Archive/next tests

- The [March S91 spectral implementation](https://github.com/eliottcassidy2000/math/blob/20d6c0a539f4466b4939ce1c128bae8684885183/04-computation/exact_mixing_detector_s91f.py) recovers named eigenvalue multiplicities rather than keeping only the scalar trace. Its numerical rational reconstruction is not used as a rigorous nullity test here; the finite coefficient equations are integer-exact, and the modular unit subgroup supplies balance.
- [Unequal-denominator fibers](https://github.com/eliottcassidy2000/math/commit/ae300ffd37f10b4c253269b5353cba68fa331018) distinguish actual physical multiplicity from effective precision. The present map preserves every product capacity, not merely a sum. [Named orbit circulations](https://github.com/eliottcassidy2000/math/commit/0f0310b645f400af5a032fa6c57689b1d6ce80c0) likewise require literal edge balance before quotienting.
- The [Hamilton-spine recursive state card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) records why a scalar fiber count is not a sufficient continuation register. Here the retained phase and starting point support a constructive integer solution.
- Next: elementary T=6 and T=3 remain open. In local search a periodic T=6 bank attained seven negative entries, all -1; this is not an exclusion. The one-coset hypothesis erases quadratic interactions exactly; for several cosets the extra term u(x)u(x+a_j) needs its own signed/positive bank. No global Collatz, Gilbreath or unrestricted tournament distance conjecture is proved.
