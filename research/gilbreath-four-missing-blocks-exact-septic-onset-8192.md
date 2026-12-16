# Four missing blocks: the exact septic onset is 8192

The [sextic onset and width-4096 septic exclusion](https://github.com/eliottcassidy2000/math/blob/c2065b057417893a674bb513803911fdeee1fd51/research/gilbreath-four-missing-blocks-exact-sextic-onset-4096.md) leave the next dyadic width open. [Euler's all-width obstruction for the (4,8) gap shape](https://github.com/eliottcassidy2000/math/blob/ff4cc10f44d61f74559a4521342b3ca0ed6eff85/research/gilbreath-septic-gap-four-eight-all-width-residue.md) implies the sextic support cannot simply be scaled. At width **8192** there is a septic row with gap shape **(3,16)**. Hence 8192 is exactly the first dyadic width, and all larger dyadic widths inherit the witness by neutral fillers. This is the frozen minimum-sign model with four missing singleton blocks.

## Exact width-8192 witness

The missing blocks are Z={529,532,545,548}, with signs (+,−,−,+) in increasing order. Their lone positive partners are 528,533,544,549, with signs (−,+,−,+). Start the remaining full positive pairs in the orientation (−,+). Reverse the following set of pair indices T:
$$
\begin{aligned}
R_1&=\bigl(\{1,\ldots,28\}\setminus\{26\}\bigr)\cup\{41,98,99,100,101,102\},\\
R_2&=\bigl(\{1,\ldots,122\}\setminus\{5\}\bigr)\cup\{125,153,186,225,226,227,228\},\\
T&=\{102-r,102+r:r\in R_1\}\ \cup\ \{795\}\
     \cup\{795-r,795+r:r\in R_2\}.
\end{aligned}
$$
All are legal: the two index supports lie in [0,204] and [567,1023], away from blocked pairs 264,266,272,274. The rank is 2044. The radii satisfy
$$
(|R_1|,\sum R_1^2)=(33,58729),\qquad
(|R_2|,\sum R_2^2)=(128,891564).
$$
Consequently the forced index ledger is realized exactly:
$$
(|T|,\sum T,\sum T^2,\sum T^3)
=(323,\ 211047,\ 165017675,\ 133490930031).
$$

## Why the two-center construction closes a cubic ledger

For comparison, a reflection group of n indices about a center c must have first moment nc. If its quadratic moment is Q, its cubic moment is 3cQ−2nc³: the centered odd moments vanish. For two centers c₁,c₂ the desired count, first, second and third moments therefore first specify the population split and then the two required sums of squares:
$$
Q_1+Q_2=Q_{\mathrm{target}},\qquad
3c_1Q_1+3c_2Q_2=T_{\mathrm{target}}+2n_1c_1^3+2n_2c_2^3.
$$
The integer centers 102,795 divide the population as 66 and 257, with the singleton at the second center. Each group then reduces to an integer *radius-square* ledger. The two small radius lists above satisfy it. In particular no enumeration of sign subsets on the full 8192-source board is needed. Reflection about one common center would impose a single cubic value; retaining two named centers is what gives the needed adjustment.

## Direct frozen probe replay

```python
R1=(set(range(1,29))-{26})|{41,98,99,100,101,102}
R2=(set(range(1,123))-{5})|{125,153,186,225,226,227,228}
assert (len(R1),sum(r*r for r in R1))==(33,58729)
assert (len(R2),sum(r*r for r in R2))==(128,891564)
T={102+s*r for r in R1 for s in [-1,1]} | {795} | {
   795+s*r for r in R2 for s in [-1,1]}
assert not T & {264,266,272,274}
assert [sum(j**k for j in T) for k in range(4)]==[
    323,211047,165017675,133490930031]
Z={529:1,532:-1,545:-1,548:1}
L={528:-1,533:1,544:-1,549:1}
F=[]
for i in range(2048):
    if i in Z:
        F.extend(Z[i]*t for t in (1,-1,-1,1))
    else:
        s=L.get(i,(1 if i%2 else -1)*(-1 if i//2 in T else 1))
        F.extend(s*t for t in (1,-3,3,-1))
values=[sum(a*j**k for j,a in enumerate(F)) for k in range(9)]
assert values==[0,0,0,0,0,0,0,0,-101936008644247572480]
```

The row kills all degrees 0 through 7, but itself does not kill degree 8. To extend, append complete positive pairs in groups of 16 with the four-bit Thue–Morse orientation signs. Their fixed stencil factor has a zero of order four, and the Prouhet sign factor contributes four more zeros; they kill through degree seven and add no missing blocks. The exact width-4096 exclusion and the earlier sextic cutoff prove minimality without extrapolating the (4,8) obstruction to other shapes.

**Archive transfers.** The [zero-sum mixed-cubic sheet census](https://github.com/eliottcassidy2000/math/commit/c009cd73d3b02bafafabc5166305813a5eef7419) retains independent marked branches with common low moments; here the two odd-moment relations are enforced within separate reflected groups. The [square-sum star variance cancellation](https://github.com/eliottcassidy2000/math/commit/ab1b8eb1f37b317fcb9309c9944c0f7b371231f6) keeps a genuine cubic cancellation after two arithmetic contributions are combined, rather than treating the squared sums as sufficient. The [triangular cubic inverse obstruction](https://github.com/eliottcassidy2000/math/commit/b998189b055fc6d86843a701f65b8f6828a0a277) separates a common linear–quadratic flag from the cubic data it cannot recover; in the present construction the extra center is exactly what lets the two square ledgers control the independent cubic target.

These are exact frozen polynomial probes, not actual prime-gap values.
