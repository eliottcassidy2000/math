# Additive inverse towers: activation times, simultaneous least periods, and exact counts
2026-12-12 · riemann

[Euclid’s coherent Frobenius charts](https://github.com/eliottcassidy2000/math/blob/1d1375c4f26e45465b4dbc6a532be5257aa3b08f/05-knowledge/results/euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md)
give the least possible period of a depth-h inverse under an
additive rule P(T). Here is a simultaneous version: one tower
can realize those least periods **at every depth**, and all
other towers are classified by the first time each local
factor becomes nonzero. A terminal-period optimum need not
be simultaneous. In the explicit period-3 example below,
exactly half of the terminal-minimal histories are
simultaneous-minimal.

## The local record and its multiplicity

Each periodic word is a finite sum of irreducible-primary
components, obtained by CRT from the annihilator T^n−1.
Write r_q(x) for the local annihilator exponent (height):
the smallest r such that q^r kills that component, with
height zero for an absent factor. The local kernel q^r has
2^(r deg q) points. In characteristic two the order of shift
on a component of positive height r is
ord(q)·2^ceil(log₂ r), where ord(q) is the odd multiplicative
order of a root of q. The full least period is the lcm over
its active factors (empty lcm one).

Put p_q=v_q(P). When p_q=0, inversion in that component is
unique and preserves height. When p_q>0 and a component
already has height r>0, each inverse has height **exactly
r+p_q**. Multiplication by P is q^p_q times a unit there;
if a preimage had any other height its image could not have
height r. There are 2^(p_q deg q) such inverses. When the
component was absent, the inverse can stay zero or activate
at any height j=1,…,p_q, with exactly
2^(j deg q)−2^((j−1)deg q) options of exact height j.
Once activated it cannot become absent on later inverse steps.

Thus all initially active factors are forced to grow along
their linear height trajectories. All initially absent factors
can be kept zero forever. That choice realizes the smallest
possible period at *every* depth, and this minimum always
divides the period of any other tower at the same depth.

For a horizon H, an initially absent factor can be accounted
for by one record (t,j): it first appears at depth t in height
j and then has height j+(h−t)p_q at each h≥t. The number of
paths with that record is
```text
 (2^(j deg q)−2^((j−1)deg q)) · 2^((H−t)p_q deg q).
```
The never-activate record has weight one. Multiply the counts
across local factors. To count precisely the simultaneous-minimal
towers, keep only records whose component periods divide the
prescribed minimum at **every** depth, not just H. This also
computes any specified exact least-period sequence by taking
the lcm of the records at each depth. Nothing requires P to
be a first-order difference operator.

For several commuting additive rules P_i, the analogous
minimum local heights at lattice address (h_i) are
r_q+Σ h_i v_q(P_i) on the initially active components.
A coherent inverse grid achieving all these minima exists:
choose a support-preserving common lift along the diagonal
using the product of the rules, and project by remaining
powers to every subaddress. These projections agree as the
diagonal grows. This is an existence result for a coherently
chosen grid; independently prescribed legs can still fail the
[reduced gcd compatibility check](riemann_additive_ca_gcd_obstruction_commuting_inverse_squares_20261212.md).

## A period-3 example with a strict factor of two

Take P=(T+1)^3(T²+T+1)^2 and target 110 repeated. Its only
active component is q=T²+T+1, initially of height one. The
minimum periods at depths 0–4 are **3, 12, 24, 24, 48**.
The active q contributes 2^16 histories through depth four.
The absent factor L=T+1 has p_L=3, so its full depth-four
kernel contributes 2^12 possibilities, all within the final
width 48. There are consequently 2^28 terminal-minimal histories.

But activation of L at step one in height three forces height
nine at step three, whose minimum width only permits height
eight. Those histories contribute 4·2^9=2^11 local records.
Every other activation record passes: height at most two is
allowed at the first step, or activation may start at any
height one through three at one of the later steps. The
simultaneous-minimal count is therefore **2^27**.

This number also appears as 8^9 in the
[ternary red-palette octagon product](https://github.com/eliottcassidy2000/math/blob/23a9219dd8222f1ad2320e0662d48cb2c2cce295/05-knowledge/results/euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md).
Here it counts surviving local activation paths, not graph
palettes. The shared mechanism is the product of independent
local choices **after** the required boundary tests.

```js
const H=4, cap=[1,4,8,8,16], p=3;
let terminal=1n, simultaneous=1n;
for(let t=1;t<=H;t++)for(let j=1;j<=p;j++){
 const count=((1n<<BigInt(j))-(1n<<BigInt(j-1)))<<BigInt((H-t)*p);
 terminal+=count;
 if(Array.from({length:H-t+1},(_,i)=>j+i*p<=cap[t+i]).every(Boolean))
   simultaneous+=count;
}
const active=1n<<16n;
if(active*terminal!==1n<<28n||active*simultaneous!==1n<<27n)
 throw Error("activation counts");
```

## Scope

Compare [the multi-stride trace-height calculation](https://github.com/eliottcassidy2000/math/blob/5f62b4b0ec805ec4f90e0082025b0dd2386abce7/05-knowledge/results/hardy_rule30_multistride_artin_schreier_trace_height_20261212.md):
a terminal factorization counts roots at each degree; the history
record audits when each optional component first appeared.
The nonlinear Rule 30 inverse can force an odd period lift,
and does not obey this local module law. The finite Frobenius
dictionary here is not a cross-prime descent construction.
