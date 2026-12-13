# Exact cap-three Gilbreath readout by an interval polynomial

This completes the two-bit calculation once a cone is certified to
lie in {0,1,2,3}. It uses [Euler's marked cap-two gate](https://github.com/eliottcassidy2000/abstract-structures/commit/a47d0eea20ba2c6e700fb70428e57f543d62fb37)
and the [mixed-height marginal certificate](https://github.com/eliottcassidy2000/math/commit/f14f91d90c14cfc273e3974506f3c2e2c336458c);
it does not assume any intervening rail is binary.

Write each entry a=p+2h, p,h∈F₂. Take the top parity word as known.
On the top row put z_i=1+[a_i is 1 or 2], so z_i=1 exactly for
the extreme alphabet {0,3}. All additions of bits below are in F₂.
For a cell with top interval I, let P_I be its Pascal parity and
Z_I=product_{i∈I} z_i.

**Two exact rules.**
- If P_I=1 then its high bit H_I=Z_I.
- If P_I=0 and I has at least two sites, then
  H_I=H_(I−right) + H_(I−left).

At an even top site, H_{i}=1+z_i. At an odd top site the first
rule already gives H_{i}=z_i. So for a fixed parity word, every
high bit is an XOR of squarefree interval products and a possible
constant; there are no other monomials.

**Proof.** By extremal-alphabet rigidity, an apex of height 3 is
possible only if every entry of its ancestor interval belongs
to {0,3}. For completeness, induct backward from a 3 child: the
row just above an all-extreme row contains a 0,3 parent pair for
some 3; through an adjacent 0 child the two parents are equal,
and through a 3 child both are extreme. Connectedness of the row
propagates extremality all the way out. Each preceding row
contains a 3, so the induction goes to the top. Conversely on
{0,3} the integer dynamics are exactly three times Pascal XOR,
so a known odd-parity apex on the extreme alphabet is 3.
For an even child the parents have the same parity p. Subtracting
cancels p, leaving 2|h_left−h_right|. This proves the other rule.

**Polynomial-time exact box test.** Start at the target with
coefficient one and sweep backward. At a marked odd cell stop
and add its interval monomial. At a marked even internal cell
propagate a mark to both parents; combine coincident marks by XOR.
At a marked even top site add 1+z_i. There are O(n²) sites for
an n-entry cone and at most one monomial per interval. The
coefficient of interval [i,j] can literally be stored in the
upper-triangular entry for the pair of cuts (i,j+1), or as a chord
flipped from a fixed tournament reference. That encoding is exact
for this coefficient screen, not a claim about all tournament
actions.

Now pin any known z_i. A zero kills every term containing it
and a one is deleted from products. The surviving monomials
remain intervals in the sorted list of free positions. After
XOR cancellation, the polynomial is zero exactly when every
word in the parity/cap box gives a binary target; a nonzero
multilinear polynomial is not the zero Boolean function.
No Cartesian enumeration of all possible magnitudes is needed.
With parity and pinned marks supplied, the optimal set of fixed
individual additional z-reads is exactly the union of the
surviving monomial supports, since multilinear Boolean
representation is unique. This does not assert the same lower
bound for adaptive or arbitrary coded reads.

**Strict gain over the paired cap.** Consider the top box
(0,{1,3},{1,3},0). The paired marginal cap at the last cell is
2, but the true value is always 0. In this parity chart the
high-bit polynomial is

    Z_[0,2] + Z_[1,3] = z_1 z_2 (z_0+z_3).

Since z_0=z_3=1, the two products cancel. It is the equality of
the two overlapping reads, not a stronger cap on either one
separately, that closes this four-cell staircase. Conversely
(3,0,1) gives apex 2: ruling out height 3 only at the final
target does not suffice, since the intermediate 3 injects a
source through an even cell.

## Short replay (all 87,380 cap-three words of widths 1–8)

```js
function anf(p){
 const n=p.length,par=[p.slice()];
 for(let t=1;t<n;t++)
  par.push(par[t-1].slice(0,-1).map((x,i)=>x^par[t-1][i+1]));
 let w=[1], F=new Set();
 const flip=x=>F.has(x)?F.delete(x):F.add(x);
 for(let t=n-1;t>=0;t--){
  const b=Array(n-t+1).fill(0);
  for(let i=0;i<w.length;i++)if(w[i]){
   if(par[t][i])flip(((1<<(t+1))-1)<<i);
   else if(!t){flip(0);flip(1<<i)}
   else {b[i]^=1;b[i+1]^=1}
  }
  w=b;
 }
 return [par[n-1][0],[...F]];
}
function direct(a) {
 for(let j=a.length-1;j;j--)for(let i=0;i<j;i++)
  a[i]=Math.abs(a[i]-a[i+1]);
 return a[0];
}
let count=0;
for(let n=1;n<=8;n++)for(let i=0;i<1<<n;i++){
 let p=Array.from({length:n},(_,j)=>i>>j&1),[q,F]=anf(p);
 for(let z=0;z<1<<n;z++){
  const a=p.map((x,j)=>x+2*(x^1^(z>>j&1)));
  const h=F.reduce((s,c)=>s^Number((z&c)===c),0);
  if(direct(a)!==q+2*h)throw Error('decode');
  count++;
 }
}
if(count!==87380)throw Error('count');
```

This solves the continuation test **conditional on a certified cap
of three**. It does not show that the required prime cones enter that
cap, nor that their surviving interval polynomials all vanish.

## The first unresolved prime depth at 63,645 is certified

Use the prior wider cap replay and print the first 42 caps at
half-gap depth 63604 (in its C program, u[h][0…41] after updating
row t=63604, with N=65536, X=1200000, 128 marked columns and
product limit 4096). The displayed prefix is

    0,1,0,0,1,0,1,1,1,1,1,1,3,3,3,3,3,3,3,3,3,2,2,2,2,2,2,3,2,2,3,2,3,3,3,3,2,2,2,2,2,3.

These caps include their correct parity bits. At depth 63645 the
cap-three high-bit polynomial before fixing the certified cold
marks is exactly

    Z_[0,35] + Z_[2,37] + Z_[4,39] + Z_[6,41],

in zero-based ancestor positions. The target's parity is even.
Each term contains a pinned z_i=0 (an odd cap-one site), so the
polynomial vanishes. The old cap at this target was 2 but the
new certified value is 0. The same cap-three test fed the old
boxes of heights up to 40 did not certify it; height 41 is the
first successful read in that scan. This certifies one formerly
unresolved actual prime apex without enumerating all products of
upper values, and does not infer an all-depth prime law.
