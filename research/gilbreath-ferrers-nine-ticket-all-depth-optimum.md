# The nine-ticket overlap optimum holds at every finite depth

Extends [Euler's exact census through five rows](https://github.com/eliottcassidy2000/math/blob/36a4d8fc6f9a2a580cf505cc60388dbed9a2ad71/research/euler-ferrers-nine-ticket-finite-depth-census.md) using the [finite carry machine](https://github.com/eliottcassidy2000/math/blob/efd342d2b183072de4c7af6ebcb3917d82384daa/research/gilbreath-ferrers-reciprocal-base-exact-deficit-machine.md). For three positive panels, nine tickets and r=1/8, (2,3,4) minimizes the deficit tail at every tolerance and every finite depth h. It ties (1,3,5) at h=1; at each h>=2 it is uniquely optimal up to permuting labels (strictly better somewhere against every other bank).

Use integer units 9*8^h for budget lengths. Thus successive digit sums differ by gaps of size 7 times their integer difference, and we omit the common final budget interval of length 9 when comparing. Let H_h denote the multiset of gaps strictly larger than unit in digit-sum units (before multiplying by 7). Define
```
G_d = (5*8^(d-1)+9)/7       (d>=1), so G_1=2.
```
The winner has exactly the nonunit gaps G_d with multiplicity 2*3^(h-d) for d=1,...,h. The tied-largest-hole competitors (1,3,5) and (2,2,5) have at least these same multiplicities at each nonunit length. Therefore they cannot beat the winner at tolerances >=7. For tolerances <=7, every ordinary gap is at least 7 and its tail is linear with slope minus the number of gaps. No bank can exceed the winner's count of 8^h distinct spends (its digits are a complete residue system); hence none improves its tail there either.

## Finite carry recurrence for the three detailed banks

Use subsets of carries {-1,0,1}, coded by weights 1,2,4. At remaining depth n, F_s is the set of possible fractional remainders in the unit interval for initial subset s, scaled by P=8^n. Its initial depth-zero points are 0 if the subset contains 0 and 1 if it contains -1. The transition on digit a maps the subset by e -> 8e+a-d, taking the union over ticket digits d and discarding carries outside the three-state range. Thus a child at digit a contributes the integer points of its set translated by aP.

For clarity write A for the multiset of nonunit internal gaps at mask 2, B at mask 4, C at mask 6, J at mask 5. At n>=1 the hull of mask 4 is [epsilon,(2P-9)/7] with epsilon=0 for (1,3,5) and epsilon=1 for the other two. Mask 5 adds just the point P to mask 4, so J=B+{G_(n+1)}. For (1,3,5) all masks containing carry zero have identical point sets with hull [0,P]. For the other two, masks 2 and 6 have hull [0,P-1]; masks 3 and 7 add just the point P to masks 2 and 6 respectively and do not alter the nonunit internal gaps. For (2,3,4) masks 6 and 7 are full integer intervals. These facts follow directly from the following transition rows (columns are digits 0 through 7), starting with the two allowed terminal endpoints:
```
               mask 2             mask 4             mask 6
(1,3,5)   3 6 5 3 7 7 6 5    3 6 4 0 0 0 0 0    3 6 5 3 7 7 6 5
(2,2,5)   2 5 2 5 3 6 5 2    5 2 4 0 0 0 0 0    7 7 6 5 3 6 5 2
(2,3,4)   2 5 3 7 7 7 7 6    5 2 4 0 0 0 0 0    7 7 7 7 7 7 7 6
```
For reproducibility, mask 1 has only digit 7 returning to mask 1; masks 3 and 7 are obtained by unioning this transition into masks 2 and 6 respectively, and mask 5 by unioning it into mask 4. Mask 0 is empty. These rules prove the hull and full-interval statements by induction. Child bins can share only an endpoint; the multiset is obtained by summing their internal gaps and adding the differences between successive child endpoints.

For (1,3,5) the two integer-root bins touch, so H=A+B. The mask rows give A'=6A+2J, B'=2A+B. For (2,2,5) and (2,3,4) the root bins add one nonunit gap 2, so H=A+B+{2}. In (2,2,5) the rows give A'=4A+3J+C+3{2}, B'=J+A+B+{2}. In (2,3,4) they give A'=2A+J+{2} (the full C bins have no nonunit gaps), B'=J+A+B+{2}. Consequently
```
(1,3,5):   H_(h+1) = 3 H_h + 5 A_h + 2{G_(h+1)}
(2,2,5):   H_(h+1) = 5 H_h + C_h + 4{G_(h+1)}
(2,3,4):   H_(h+1) = 3 H_h       + 2{G_(h+1)}.
```
Here addition means multiset addition. At depth one the three H's contain 2,4,2 copies of 2 respectively. This proves the exact winner spectrum and both termwise lower bounds. The first one becomes strict at h=2 since A_1 contains two gaps of size 2.

## The competitors with larger first-row holes

Let a=8^(h-1) and h>=2. The winner's two largest holes have length 5a+9, and its other holes have length at most v=5a/8+9. Its tail without the common final interval at tolerance 7 is exactly 16a-2: sum the nonunit counts times (7G_d-7) from the stated spectrum. Thus every tolerance in [7,v] has tail at most 16a-2, and every tolerance at least v has tail exactly 2(5a+9-u)_+.

The first-row surviving holes for (1,1,7), (1,4,4), (3,3,3) are, respectively, one of length 26a+9, two of length 12a+9, and three of length 12a+9. At u=v these alone exceed 16a-2, and for u>=v they dominate the two winner holes (in the singleton case 26a+9-u >= 2(5a+9-u) up to the winner's endpoint). For (1,2,6), the central first-row hole has length 12a+9. Its eight depth-two copies of length 12a/8+9 also survive: within each first-level child, their endpoints are 30a/8-9 and 42a/8, while an adjacent child's enclosing interval can intrude at most 2a from either end of the containing hull [0,9a-9]. Both endpoints are strictly past those intrusion strips since a>=8. At u=v the nine certified holes give (24-45/8)a >16a-2. For u>=v the largest hole alone dominates 2(5a+9-u)_+. The same count argument from below tolerance 7 completes the comparison. At depth one the seven digit lists give the stated tie and no other tie, as in Euler's census.

This is an all-depth theorem about synthetic ticket budgets, not a statement about actual prime differences.
