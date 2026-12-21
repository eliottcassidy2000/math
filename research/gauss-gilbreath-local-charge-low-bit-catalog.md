# Local Gilbreath charge depends on a short register of Pascal bits

Use [Littlewood's state-free restart](./littlewood-gilbreath-pascal-charging-window-state-free-restart.md). For distance j and a window of length j+s, let C(j;z) be the minimum weight of a binary report y satisfying D^j y=z for the s local source bits z. This is the exact universally guaranteed odd charge, not the number of odds in any chosen report.

## Two exact compression rules

1. Write j=2^v k, k odd, u=2^v. Since D^j=(1+S^u)^k, separate row and column indices modulo u. A lane with s_r syndrome bits has exactly k+s_r report bits (an empty lane contributes zero). Therefore C(j;z) is the sum of C(k;z^(r)) over the u decimated lanes. In particular for s<=u the answer is exactly wt(z), and for s<=2u it is the number of decimated lanes containing at least one 1.
2. At any distance j (including zero), for a syndrome of length s>=1 set P=2^ceil(log2(s)). Then **C(j;z)=C(j mod 2P;z)** for every z. Thus a short local numerical ledger needs only one more low bit beyond the syndrome's enclosing dyadic scale, even if the actual distance is huge.

## Proof of the low-bit rule

A column of the s-by-(j+s) Pascal window is a length-s word from the indicator of Lucas support S_j={i: i is a bitwise subset of j}, extended by zeros at both ends, possibly read in reverse. A minimum-weight solution expresses z as the XOR of that many column patterns. Repeated copies of an identical nonzero pattern are immaterial: any minimal solution uses at most one. Thus the charge depends only on the *set* of nonzero column patterns.

Divide the integer line into P-blocks. Each occupied block has the same motif, the Lucas support of j mod P, and occupied block indices themselves form the Lucas support of floor(j/P). A window of length s<=P crosses at most one block boundary. The pairs of occupancy types 01 and 10 exist at the outer edges, 00 exists away from support, and 11 exists exactly when floor(j/P) is odd: an even integer's Lucas support has only even indices, while an odd integer's contains 0 and 1. Internal windows see only the motif or zero. Hence the column set depends on j mod P and on the next bit, proving the claim. The restriction to j+s actual columns does not omit any nonzero pattern: a window sees support only if its index lies between the two displayed extremes.

## The first three local ticks on an odd lane

For s=1 the charge is z, and for s=2 it is OR of the two bits. For s=3 order the syndrome by binary codes 0 through 7. At odd k=1 mod 4 the cost table is
```
0,1,2,1,1,2,1,2
```
and at odd k=3 mod 4 it is
```
0,1,2,1,1,2,1,1.
```
Indeed, Lucas support is a succession of runs of ones of length 2 in the first case, at least 4 in the second; gaps are at least 2 and 4 respectively. In the first case 010, 101, 111 are the only nonzero patterns not given by one column, in the second just 010 and 101. Each missing pattern is an XOR of two present patterns. This yields explicit startup charges through 3u local bits at distance j.

I independently compared the complete syndrome cost tables for s=1,...,8 and j=1,...,256 to their reduced distances (2,048 full table checks). The proof works at any scale. This is a startup lookup for the anchored cooling pipeline, not an increase of the certified terminal-gap ceiling by itself.
