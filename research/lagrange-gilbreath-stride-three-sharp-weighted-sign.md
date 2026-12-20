# A sharp weight threshold for the five-read, stride-three parity law

The [rank-stride conservation card](https://github.com/eliottcassidy2000/abstract-structures/blob/0df843a1bd320bda957980ad9a5a5ce300aa9122/abstract-concepts/gilbreath-rank-stride-cross-slice-conservation.md) gives three joint laws for five terminal reads and stride three, with no separate-slice laws. The [common-weight conservation rule](https://github.com/eliottcassidy2000/abstract-structures/blob/2e26feb25e36fcd5d66aaca3a6afdfc98cc7ca2a/abstract-concepts/shannon-gilbreath-weighted-cross-phase-conservation.md) bounds weighted sums by variation. Here the extra rank information makes the **exact conditional extremal bounds** available for all three laws together, including an interior-state sign change at a specific weight ratio.

## One future bit is already committed

Use the card's eight lane bits x_0,…,x_7 modulo simultaneous complement, with one step R followed in order notation by R(x+e e_0), where R shifts every bit one place toward increasing index modulo eight and e is the marked apex flip. Any flip tape is realizable on model sign tapes. On a stride-three block with flips e_0,e_1,e_2 (now scalar subscripts denote time), the output is Y=R³X plus those three flips in positions 3,2,1 respectively. All sums inside a parity bit are mod 2.

Take A=X_3+X_7, B=X_0+X_4 and L=X_1+X_5. The three joint conservation potentials are the functions of (A,B), modulo constants: all pair characters at separation four belong to the visible ideal (1+x)^4, and A,B ignore the two silent destination coordinates 1,2. Both h(X) and h(Y) are thus determined from the initial five reads at the sampled block, since only its first flip affects h(Y). In particular L is itself visible at the initial cut. The explicit update is
```
A(Y)=B(X)+e_0,   B(Y)=L(X),   L(Y)=X_6+X_2+e_2 .
```
The first future pair is arbitrary in its A bit, but its B bit is fixed at L(X). Every sequence of pairs thereafter is attainable without further restriction: on each block choose e_0 to set the next A and e_2 to set the B two blocks ahead. Here changing e_2 does not change the already specified next (A,B). A direct replay checked all 4,096 combinations of the starting eight bits and the first two proposed pairs.

## Exact extrema for any monotone tail weight

For weights w_0>w_1>…>0 tending to zero, let the signed read be h_j−h_(j+1), for any real h=h(A,B). Let m and M be the minimum and maximum of h over all pairs, and m_L,M_L the extrema over B=L(X) only. Writing d_1=w_0−w_1, the exact minimum and maximum of the weighted tail from a known initial state are
```
min = w_0 h_0 − d_1 M_L − w_1 M,
max = w_0 h_0 − d_1 m_L − w_1 m .
```
Summation by parts gives the formula: every future value has a nonnegative weight drop, the first value is confined to its marked two-point set, and every later value can attain the freely chosen extremum. These are bounds on actual prime-color tapes too, but attainment is asserted only for model sign tapes.

In particular choose h=A+2B and initial h_0=1, L=1. The weighted tail ranges between −2w_0 and 2w_1−w_0 in the sense of attained extrema (not a claim of filling the interval). For geometric weights w_j=r^j it is strictly negative on **all** model tapes if r<1/2; at r=1/2 an exact zero is possible; when r>1/2 both signs occur. The near-cut loss of one bit, not the total potential oscillation, produces that threshold. This is a discrete sharp sign law, not a smooth Gaussian crossing or an estimate on the integer prime-2 wall.
