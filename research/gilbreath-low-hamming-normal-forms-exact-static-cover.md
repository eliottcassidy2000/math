# Exact static cover on every low-Hamming normal form

The [low Hamming-work spectrum](https://github.com/eliottcassidy2000/math/blob/1bae42445e2d444a6aa2412a9c7c9a88d5127170/research/gilbreath-hamming-spectrum-first-accumulation-and-next-gap.md) leaves four shape families below 43/27. The [dyadic dilation transfer](https://github.com/eliottcassidy2000/math/blob/4988d930a47458fd9ee5ae199fa3f5e7318ca88c/research/gilbreath-dyadic-dilation-exact-cover-hamming-transfer.md) explains the one-parity case and notes the mixed-rail example at 3/2. Here are exact formulas across all four undilated normal forms. Static cover is normalized by the one-pulse cost 2·3^(h−1) at horizon 2^h. Translation, reflection, and multiplication by a fixed common Pascal derivative preserve the leading cover coefficient. Dilation is handled separately by the cited dilation transfer, and does not generally preserve this cover coefficient.

Put T=2^s, s≥1, D=1+X, and let w_s=3/2−1/(2·3^s). Write R_n=1+X+…+X^(n−1). Then the normalized static-cover coefficients are
```
1+X+X^T:       w_s
1+X+X^(T+1):   3/2  (all s, not just s=1)
R_(T-1):       w_(s-1)
R_(T+1):       w_s.
```
The first and the last two equal their Hamming coefficients. The mixed family 1+X+X^(T+1) is where the workloads separate for every scale. Thus inside the low-Hamming classification the static cover attains the Hamming accumulation point via an infinite undilated family. This does not classify clusters outside that Hamming range.

## Exact finite horizon

Let H=2·3^(s−1), count layers through T·2^m (exclusive, m≥1), and write W=3^m, R=(W+1)/2, S=3^(m−1), G=(S−1)/2. Replacing R_(T±1) by D R_(T±1)=1+X^(T±1) only shifts the layer index; the exact formulas below for that pair are for the two displayed differences, not for the unshifted runs:
```
1+X+X^T:       H W + (H−1) R + S−G
1+X+X^(T+1):   H W + H R + 1
1+X^(T−1):     (H−1) W + H R
1+X^(T+1):     (H−1) W + (H+3) R − G − 2S.
```

## Keep the two terminal low blocks distinct

Write row j=uT+r, 0≤r<T. Let a be the binary Pascal stencil of u, f that of r. Denote by w,rn,sn,gn the weight, run count, number of singleton runs, and number of single-zero gaps between runs of a. At high index i write x=a_i,y=a_(i−1). In 1+X+X^T and 1+X+X^(T+1), the coefficient pair multiplying unshifted/shifted compact stencil f is (x+y,x) or (x,x+y). In the two-pulse tape 1+X^(T+1) or its companion X+X^T (a translate of 1+X^(T−1)), it is (x,y) or (y,x). Thus for r≤T−3, where copies cannot touch, per-row costs are
```
three pulses:     w C(f) + rn C(Df);
two pulses:    2 rn C(f) + (w−rn) C(Df).
```
At r=T−2, f has all the even sites in a T-block; the possible nonempty blocks are even sites E, odd sites O or the entire even-length block F. Each costs T/2. At r=T−1 the stencil is full and a shifted copy spills by one edge. The exact last-two-residue table is
```
seed               r=T−2                              r=T−1
1+X+X^T            (T/2)(w+rn)−rn+sn                  (T/2)w+rn−gn
1+X+X^(T+1)        (T/2)(w+rn)                        (T/2)w+rn+sn−2gn
1+X^(T−1)          (T/2)(w+rn)−rn                     T rn
1+X^(T+1)          (T/2)(w+rn)−gn                     (T+2)rn−2sn.
```
At the penultimate residue, two odd end-runs joined across any intervening full even blocks save one cover vertex. The four cases, respectively, count: a non-singleton run end O→E; no such joins (a singleton gap before a long run cannot occur in one Pascal mask); one O→F…→E join per run; one O→E join across a singleton high gap.

For the final residue, list each block's leading edge, then its remaining T−1 equal edges. In order the pairs of bit values are
```
(a_i, a_(i−1)),
(a_i+a_(i−1)+a_(i−2), a_(i−1)),
(0, a_i+a_(i−1)),
(a_i+a_(i−2), a_i+a_(i−1)).
```
In the first case each high run of length l contributes Tl/2+1, and a singleton gap joins an odd tail to the next first edge saving one. In the second case a long run again contributes Tl/2+1; a singleton contributes T/2+2, and a singleton gap between singleton runs cancels two adjacent end contributions. In the third each high transition contributes an isolated (T−1)-run. In the fourth a long run yields two charged runs of length T+1; a singleton costs T, and joining through a singleton gap removes two terminal edges without changing their cover. These counts use the fact that all runs of a Pascal mask have the same length (a power of two), with gaps at least that length.

Sum the nonterminal low residues using sum C(f)=H, C(f_0)=1 and C(f_(T−2))=C(f_(T−1))=T/2. Then the four last-residue corrections give the finite formulas above because the high-row sums of w,rn,sn,gn are W,R,S,G. This also checks the leading coefficient without making any prime-height assertion.

Direct finite checks compare all four formulas for s=1,…,6 and m=1,…,4, i.e. 96 comparisons.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/7606c6167d8bc40a48d4a176d96140b74309b8dd/04-computation/gilbreath-low-hamming-families-exact-static-cover.js) computes the covers by literal erosion of the switch word, independent of the terminal-block calculations.
