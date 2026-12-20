# The exact six-fixed runner-up

In the [six-name fixed staircase problem](https://github.com/eliottcassidy2000/math/blob/f0fb288a1fddbcb864ea4e923dcb75a037711abd/research/shannon-staircase-six-fixed-exact-optimum.md), the runner-up moves just the winning outside active site from 6 to 8. Thus it uses active {0,2,4,8}, inactive {1,3}, uniquely up to lattice-preserving translation and reflection. Its normalized slope is

    5/8+(16259/14700) C+(127424/99225) C² = 1.2842029300663658,
    C=4/π².

The winning slope 1.3059594843794442 is separated from it by 0.0217565543130784. Every other layout is at most 1.284194081533. This gap refers to the whole score, not a single quintic coefficient as in the [first accumulation family](https://github.com/eliottcassidy2000/math/blob/9df946775c6c2dfe661d35379d9f828beb5b4395/research/hadamard-staircase-quintic-complete-first-accumulation-family.md).

Exact replay: in the linked six-fixed certificate change the threshold to 12842*T/10000, increase the permitted largest split to 512, and on an unclosed singleton record a copy of its gap array instead of throwing. Only the following exceptions remain beyond the two already recognized winning configurations:
```
gaps 1,1,1,1,4; active positions 0,2,4,5 (zero-based ranks)
gaps 4,1,1,1,1; active positions 0,1,3,5
```
There are 2298 input or descendant boxes, including 1177 closed by interval arithmetic. The largest rounded bound of a closed box is 1284194081533 at scale 10^12. The least-gap splitting rule is unchanged, and no infinite box is left open.

To evaluate the runner-up, use D=105 in the [integer score recipe](https://github.com/eliottcassidy2000/math/blob/cd798e1719dcf2a7493c7c7aebfd078d2a5bb649/research/shannon-staircase-fixed-two-actives-budget-and-six-read-witness.md). All score signs certify with the same broad interval for C as in the original note. The signed sums are (80,1560864,19980083200); divide by 128, 128D² and 128D⁴ respectively. Finally the sharper rational lower bound C>0.4052847 (for example from π<3.1415927) makes this polynomial exceed 1.2842, hence ranks it above every closed interval box. This is a statement about fixed banks in the local bulk model only.