# Prescribing a prime before constructing the two tournaments

**FINITE-EXACT.** Fix the independently recertified prefix extended by its literal receipts, $B=4{,}294{,}969{,}295$, and the reported single-pass prefix extended by its own receipts, $B'=34{,}359{,}740{,}367$. Before running the inverse, choose the first prime strictly above each of $B/7,B,B'$. The following six strong tournaments realize each prescribed prime and its sevenfold. The addresses use the inherited $F_1(b,e)$ convention, which reads the binary words for $b-1,e-1$. [Prefix provenance and construction](../chanpak_prime_frontier_selector_20261118/README.md) · [Independent lower replay](../../../session203/coverage-recertification/README.md) · [Upper and lower bands of 1,000 odd targets](../chanpak_prime_frontier_selector_20261118/targeted/PROOF.md)

| Selection | Prime | $F_1(b,e)$ at the prime | Order | Sevenfold | $F_1(b,e)$ at the sevenfold | Order |
|---|---:|---|---:|---:|---|---:|
| $q$, first above $B/7$ | 613,567,049 | (3, 115822557) | 31 | 4,294,969,343 | (73, 37888599) | 35 |
| $p$, first above $B$ | 4,294,969,319 | (1, 3778810044) | 34 | 30,064,785,233 | (1, 21256812458) | 37 |
| $s$, first above $B'$ | 34,359,740,407 | (1, 20223111347) | 37 | 240,518,182,849 | (1, 196920560356) | 40 |

The existing sevenfold atlas gives the first row's upper address and its outgoing masks, as well as upper witnesses for the next fifteen primes. Its lower height already lies in the independently recertified prefix. The second row gives short explicit addresses for two values already covered by the larger single-pass prefix. Both heights in the third row exceed $B'$. These three selections test separate witnesses at chosen integers. A proof for every prescribed prime, or a common ribbon substitution realizing both heights at these selections, remains **OPEN** here. [Earlier sevenfold atlas](../chanpak_moonshine_prime_blocks_20261118/SEVENFOLD_PRIME_ATLAS.md) · [Archived upper masks](../chanpak_moonshine_prime_blocks_20261118/frontier_guard_witnesses.json)

The cutoff certificates use integer arithmetic. Every composite integer $n\ge2$ has a divisor between 2 and $\lfloor\sqrt n\rfloor$. For each of the three cutoffs the checker starts at $\lfloor x\rfloor+1$, finds a proper divisor of every integer before the displayed prime, and tests that prime through its integer square root. For each address it regenerates the outgoing masks and path count, checks that every vertex reaches and is reached from vertex zero, and compares the first row's upper masks to the atlas receipt. Run `python3 targets.py` from this directory. The companion marked-cycle computation counts the odd cycles and their disjoint pairs directly in the six graphs. [Target and path replay](targets.py) · [Independent marked-cycle replay](marked_targets.py)

To repeat the search for any one of the six heights, run the following from the inherited selector's directory, replacing the displayed argument by that height. A bound of one suffices in the last two rows. A bound of 73 covers all six targets. [Target-first inverse](../chanpak_prime_frontier_selector_20261118/construct.py)

~~~~sh
python3 construct.py 240518182849 --no-archive --b-limit 73
~~~~

## Exact gain in the disk density

**PROVED from the six witnesses and ordinal products.** Retain the normalization $c_S=\sum_{h\in S}h^{-2}/\zeta(2)$. In the finite prefix let $U$ be the reciprocal-square Euler product over the attained odd primes through $B$ other than 7. Let $V$ be its subproduct over primes above $B/7$. The earlier enlarged bank has the ribbon prime $r=80{,}249{,}644{,}331$ and its sevenfold. Its other three generators have disjoint fresh prime coordinates. Write
$$
 J=\prod_{g\in\{34{,}359{,}738{,}421,\ 34{,}359{,}739{,}333,\
                        7\cdot4{,}908{,}534{,}053\}}(1-g^{-2})^{-1},
 \qquad d=(1+3^{-2})/49 .
$$
Its density is $L_*=(J/\zeta(2))\{U/[(1-7^{-2})(1-r^{-2})]-dV\}$. [Proof of the starting density and prime-tail bound](DENSITY.md)

Let $L_{\rm targets}$ be the density after adjoining the six displayed heights. Then
$$
 L_{\rm targets}=\frac{J}{\zeta(2)}
 \left\{
 \frac{U}{(1-7^{-2})(1-r^{-2})(1-p^{-2})(1-s^{-2})}
 -dV(1-q^{-2})
 \right\}.
$$
The primes $p,s$ are fresh and each has its own sevenfold. They allow arbitrary powers in all 7-adic strata and supply a repairing prime at exponent one. The prime $q$ already occurs in $U$. Its sevenfold removes precisely the $q$-divisible cofactors from the excluded single-seven product, changing $V$ to $V(1-q^{-2})$. The prime coordinates of the three generators in $J$ stay disjoint from $r,p,s,q$, so their multiplicities can still be read independently. In particular the exact gain over the previously credited bank is
$$
 \frac{J}{\zeta(2)}
 \left[
 \frac{U}{(1-7^{-2})(1-r^{-2})}
 \left(\frac{1}{(1-p^{-2})(1-s^{-2})}-1\right)
 +\frac{dV}{q^2}
 \right]>0 .
$$
Both formulas count distinct gcds. Multiple tournaments realizing the same gcd contribute only once. The fifteen further sevenfold receipts in the atlas can also be credited by multiplying the excluded-cofactor product by $1-q_i^{-2}$ for each of those additional $q_i$, since each $q_i$ is already a prefix prime above $B/7$. For the additional paired disk-module prime $u=79{,}465{,}344{,}383$, its independent prime coordinate similarly replaces $U$ by $U/(1-u^{-2})$ in the enlarged expression. [Disk-module witnesses](README.md)

The full tournament density is at least $L_{\rm targets}$. Equality of the full density with the admissible target density remains **OPEN**. [Archived sixteen prime/sevenfold receipts](../chanpak_moonshine_prime_blocks_20261118/frontier_guard_witnesses.json)
