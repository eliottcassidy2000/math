# LRC endpoint separators carry one interval per row

**Status: PROVED** as an exact counting rule on speed-adapted clocks. It extends the [endpoint-length factorization](riemann_lrc14_endpoint_length_factorization_20261210.md) into connected row graphs. There is no uniform LRC bound here.

At an anchored left endpoint t=(14j+1)/(14v), another speed w has period q=v/gcd(v,w) in j. Write r=w/gcd(v,w)=14k+r_0, 0<=r_0<14. Its phase numerator is
`r_0 + 14*((rj+k) mod q).`
The row's upper length requirement and lower/ownership tests therefore amount to requiring (rj+k) mod q to lie in one ordinary interval I of integer residues. The rule includes empty intervals and open endpoints converted to integer inequalities. Since gcd(r,q)=1, this change of coordinates is a bijection.

## Projecting a row to a separator

For any g dividing q, write |I|=g a+b with 0<=b<g. For a prescribed j=x mod g the number of compatible row residues is exactly
`a + 1_((r x+k) mod g belongs to the cyclic interval J),`
where J starts at the first point of I reduced mod g and has length b. Every complete block of g points of I contributes once to each separator class. Only the last b points remember the phase. Thus even a huge separator does not require a full table for a single row.

For two rows with periods q_1,q_2 and g=gcd(q_1,q_2), let A_i be the set of separator residues on which its indicator is one. The exact joint count modulo lcm(q_1,q_2) is
`g a_1 a_2 + a_1 b_2 + a_2 b_1 + |A_1 intersect A_2|.`
It follows by multiplying the two fibre counts at the **same** x and summing; CRT then supplies one joint time residue per pair of compatible row residues. To compute the final term, change coordinates to (r_1 x+k_1) mod g, so A_1 becomes one range or two ranges if it wraps. Membership in A_2 becomes (alpha i+beta) mod g < b_2 after translating its interval start to zero. Count each range by the difference of the two floor sums for alpha i+beta and alpha i+beta-b_2. [Euclidean floor sum](https://atcoder.github.io/ac-library/master/document_en/math.html#floor_sum) needs logarithmically many arithmetic steps in g. Thus a two-row interaction can be counted without a separator scan. This is an arithmetic-step bound, not a claim of unit-cost arithmetic on arbitrarily large integers.

## Forest version: exact local factors without full row-period tables

Take the row graph with edges wherever gcd(q_i,q_j)>1, and suppose it is a forest. For an edge e=(i,j) put g_e=gcd(q_i,q_j). The g_e incident to a vertex are pairwise coprime: a prime in two of them would join its two neighbors to make a triangle. Consequently G_i=product_(e incident to i) g_e divides q_i. For given edge labels x_e mod g_e, apply CRT at vertex i to get its single separator residue x_i mod G_i. The projected row formula above with g=G_i gives a local factor f_i(x_i).

Then the total count mod lcm(q_i) is
`sum_(all edge labels x_e) product_i f_i(x_i).`
Indeed the labels record every nontrivial pairwise agreement. After choosing the row residues independently in their indicated fibres, generalized CRT gives exactly one compatible global residue; conversely each global residue determines its edge labels and each of its row residues. The formula can be evaluated by message passing on the forest. It is not a logarithmic bound for a whole tree: a vertex joining several modular intervals may require a larger computation. Multiply by v/lcm(q_i) when counting j modulo the anchor period v.

**Finite control.** For v=2100 and rows w=98,385, test the ordinary good window, with no earlier-owner exclusions. The periods are 150 and 60, with g=30. Their interval lengths are 128 and 51, so (a_1,b_1)=(4,8), (a_2,b_2)=(1,21). The two phased remainders overlap on six classes, not on their average-product surrogate. There are exactly 218 joint residues mod 300, hence 1526 starts modulo 2100:

```python
v = 2100
def good(w,j):
    return v <= (w*(14*j+1)) % (14*v) <= 13*v
x = [sum(good(98,j) for j in range(u,150,30)) for u in range(30)]
y = [sum(good(385,j) for j in range(u,60,30)) for u in range(30)]
assert sum(a==5 and b==2 for a,b in zip(x,y)) == 6
assert sum(a*b for a,b in zip(x,y)) == 218
assert sum(good(98,j) and good(385,j) for j in range(v)) == 1526
```

The paired cyclic intervals work at the selected anchor and cutoff. Collapsing them to just masses would erase exactly the shared phase repaired by the separator construction.
