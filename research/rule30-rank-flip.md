# The Rule 30 center flip is a local function of strictly eastern collisions

**PROVED with a FINITE-EXACT certificate.** Both endpoints of the time
window are sharp, even if every product farther east is available.
There is an exact transfer to the center's real effective rank and
a transfer within one unit to its binary cut rank. **OPEN** whether
the relevant function of the products has growing rank on the
single seed. The rank of the raw products can be lost in the map.

Write
\[
 x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1)),\quad
 c_t=x_t(0),\quad N_t(j)=x_t(j)x_t(j+1).
\]
No center cell occurs in the inputs below. The
[earlier four-product comparison](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-18.md#what-three-raw-products-lose)
found frozen ambiguities. A frozen row can change the inferred
center color while keeping its **change of color** fixed. We seek
a finite window preserving just that change, even at a transition
into or out of a frozen state.

## A thirty-bit test

For \(t\ge1\) take the following masks in date order. Bit \(j-1\)
reads \(N(j)\), so mask 1 would read the product on sites 1 and 2.

| Offset from \(t\) | −1 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Decimal mask | 46 | 15 | 63 | 3 | 59 | 7 | 46 | 4 | 8 |

Call these data \(Y_t\). There is a fixed Boolean function \(\Phi\)
on attainable readings for which
\[
                  \boxed{\Phi(Y_t)=c_t\oplus c_{t+1}.}             \tag{1}
\]
It works on any eight-site strip \(1,\ldots,8\) with arbitrary
center and site-nine inputs. It uses products through \(N(6)\)
only. Site eight is required in the evolution used by the proof.

Here is a definition of the function by a small finite search. For
a strip state \(x\in[0,256)\) with its western site in the low bit,
put \(J(x)=x\mathbin{\&}\lfloor x/2\rfloor\). Start with all states
and a zero accumulator. Filter the states at each offset by the
masked value of \(J\). Advance all survivors by all four choices
of \(u,v\in\{0,1\}\) using
\[
 x'=((2x+u)\mathbin{\rm XOR}
       (x\mathbin{\rm OR}\lfloor x/2\rfloor
         \mathbin{\rm OR}128v))\bmod 256.
\]
XOR \(u\) into the accumulator at offsets 0 and 1 only. Take the
unique final accumulator. On an impossible input one can return zero.

### Why the value is unique

Run two arbitrary histories in parallel. A pair passes mask \(m\)
if \((J(x)\oplus J(y))\mathbin{\&}m=0\). Label a pair edge by
the XOR of its two \(u\) inputs. Compute two sets independently.

* Start with all pairs passing offset −1. Take all successors and
  filter by offset 0. The two set sizes are 12,160 and 7,464.
* Start with all pairs passing offset 7. Repeatedly keep all
  predecessors passing the next mask in reverse order through
  offset 2. The sizes are 40,960, 24,576, 5,536, 1,880, 1,442, 2,086.

The [checker](../04-computation/experiments/eight_rule30_flip.py)
enumerates every two-edge path from the forward set to the backward
set with its middle state passing offset 1. **Zero** have unequal
edge labels. This proves (1), since the XOR of those labels is
the discrepancy of the two proposed answers. This also gives an
independent way of checking the single-history decoder. Deleting
any one of the 30 reads admits a discrepancy on this controlled
strip. The mask was obtained by greedy deletion. Minimal cardinality
among all masks and the necessity of each read on the line are open.

## Both time endpoints are necessary on the integer line

These witnesses allow arbitrary initial rows. They concern even
observers seeing all \(N_s(j)\), \(j\ge1\), at the retained dates.

* **No past.** At the first date take two rows with ones precisely
  on residue 0 or residue 1 modulo three, respectively. All products
  are zero. Both rows become all ones in one tick, yet only one
  center flips. All future data agree. These rows can occur at any
  positive date as well. Every prescribed whole row has a preimage.
  For each finite interval choose its two right inputs and solve
  successively west, then use compactness.
* **Only six future dates.** Start the eastern half at the comparison
  date with all zeros in one history and \(0101\ldots\) in the other,
  read from site one east. Prescribe the six center inputs starting
  at this date as \(010000\) and \(110110\). The center flips only
  in the first history. The full eastern product masks on dates
  \(0,\ldots,6\) relative to this date in both histories are
  \(0,0,0,1,0,4,0\). This is direct iteration. Beyond the advancing
  front the initial zero or alternating background stays fixed.
  Prepend as many dates as desired with center 0 and 1 respectively,
  preserving the two initial eastern backgrounds. All earlier
  products are zero. Extend the center drivers arbitrarily and
  generate the eastern half forward. The inverse equation
  \(x_s(j-1)=x_{s+1}(j)\oplus(x_s(j)\lor x_s(j+1))\)
  defines the entire west, so these are honest whole-line solutions.

The two static rows with ones on opposite parity classes also show
that even all product dates need not determine the absolute color.

## Transferring rank without the starting color

Take any starts \(b_y\ge1\), width \(w\ge2\), and form the binary
matrix \(C_{xy}=c_{b_y+x}\) for \(0\le x<w\). Put
\(G_{xy}=\Phi(Y_{b_y+x})\) for \(0\le x<w-1\). Consecutive row
differences and the first row constitute an invertible row operation.
Consequently
\[
      \operatorname{rank}_2 G\le\operatorname{rank}_2 C
               \le 1+\operatorname{rank}_2 G.                     \tag{2}
\]
The same statement applies to arbitrary translates of a length-\(w\)
window. In particular unbounded Hankel rank of the decoded flips is
equivalent to nonperiodicity. A bounded rank would give a fixed
finite recurrence for the center by linear dependence of its shifts,
and over the binary field that implies eventual periodicity.

For the signed matrix \(A=(-1)^C\) use ordinary real arithmetic and
form entirely from the products
\[
             B_{xy}=\prod_{i=0}^{x-1}(-1)^{G_{iy}}.
\]
Then \(B_{xy}=A_{xy}(-1)^{c_{b_y}}\) by telescoping. Hence
\(BB^\top=AA^\top\), giving **every singular value** and every
four-corner sign exactly. Each column may have its own unknown
starting color. In particular for \(b_y=wq+wy,\ 0\le y<q\),
\[
 D=\frac{(wq)^2}{\|BB^\top\|_F^2}
\]
is precisely the signed effective rank of the actual binary time cut.
This permits the [sparse digit test](rule30-rank-staircase.md)
using only strictly eastern collisions. Taking \(c_0=c_1=1\) for
the single seed also recovers all absolute center bits.

### Reproduction

    python3 04-computation/experiments/eight_rule30_flip.py
    python3 -O 04-computation/experiments/eight_rule30_flip.py

The two-path proof checks all 65,536 ordered strip pairs with
independent exterior inputs, without sampling possible histories.
The single-path decoder separately reconstructs 4,090 center bits
from 4,096 dates of actual products and the two initial ones.
The examples in the endpoint proof do not claim single-seed
realization. None of these results shows that growth of a joint
collision rank survives an arbitrary nonlinear map.
