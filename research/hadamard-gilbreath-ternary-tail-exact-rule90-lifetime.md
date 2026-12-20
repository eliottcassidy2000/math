# The ternary Gilbreath tail has an exact Rule 90 extinction clock

[For odd cap nine](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md), all later integer interior cells lie in {0,4,8}. Divide by four and write each ternary cell as x=p+2h with p,h bits and ph=0. For neighboring states (p,h),(q,k), the exact next two bits are

    p' = p XOR q,
    h' = (h XOR k) AND NOT(p OR q).

Thus for a known parity tape the remaining hot-bit evolution is linear over F₂, with gates determined by the parity alone. A mixed-parity comparison uniquely gives value 1; both-even comparisons are the only way to produce value 2. This retains information that one binary read loses.

Nevertheless, **the hot bits never make a nonzero parity tape outlive its first zero row**. If parity first vanishes at depth s>0, the previous row's parity is constant because all adjacent bits agree. It must be all ones by firstness, so the previous *integer* row is literally all ones, and the next is all zero. The integer first-zero depth is exactly s. If the initial parity is identically zero, divide the row by two and apply the usual binary difference clock to h instead. This argument applies to cyclic rows, and to finite rows when a positive-length zero-output row is reached. It does not say each row is binary before extinction.

## Exact lifetime census on a dyadic ring

On a cyclic row of length P=2^k, D=1+shift obeys D^P=0. Every ternary seed reaches zero within P steps, sharply (a single unit impulse reaches P). This is a statement about periodic synthetic tails, not a periodicity claim for prime gaps.

Let C(P,d)=ker D^d on P bits and W(P,d;x)=sum of x^wt(v) over v in C(P,d); 0<=d<=P. The number of ternary seeds with lifetime at most d is exactly

    2^P W(P,d;1/2) − 2^P + 2^d.

Indeed each nonzero parity tape v has 2^(P−wt(v)) compatible hot assignments, and all share its exact binary lifetime. For v=0 one must instead select the hot tape from C(P,d), whose size is 2^d by the model F₂[X]/(X+1)^P.

There is a two-branch evaluation for this polynomial. Put L=P/2. If d<=L, C(P,d) consists of (a,a) with a in C(L,d), so W(P,d;x)=W(L,d;x²). If d>L, the form is (a,a+g) with a arbitrary and g in C(L,d−L). Indeed D^L sends (a,b) to (a+b,a+b). Summing over a at each coordinate yields

    W(P,d;x) = (1+x²)^L W(L,d−L; 2x/(1+x²)).

The base is W(1,0;x)=1, W(1,1;x)=1+x. On P=8 the exact lifetime counts at depths 0 through 8 are 1,2,34,68,280,272,832,1664,3408, matching exhaustive simulation of all 6561 seeds.

The exact zero-row implication uses the interior alphabet restriction. It does not touch the prime-2 boundary in Gilbreath's conjecture.
