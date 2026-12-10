# A single integral stencil: Singleton in large characteristic, an exact digit test in small characteristic

The random regular construction retains logarithmic overhead across any fixed bank of finite fields, but changes with the bank. A complementary construction uses **one integer matrix** and attains the Singleton bound in characteristic zero and every characteristic at least the output length. Its distance in the remaining characteristics has an exact base-$p$ formula.

Fix rank $r\ge1$, distance target $D\ge2$, $m=D-1$, and $n=r+m$. Multiply each input polynomial $u$ of degree $<r$ by $(1-X)^m$, keeping all $n$ ordinary nonwrapping output coefficients. Each output uses at most $m+1$ inputs and the map has rank $r$ over every field. In characteristic zero or $p\ge n$, the first $m$ derivatives at one give a check matrix with columns in the falling-factorial basis on the distinct integers $0,\ldots,n-1$. Any $m$ columns are independent by Vandermonde (the change of polynomial basis is triangular with diagonal ones). Thus distance is at least $m+1$, and the generator itself gives equality. Every field-linear encoder of this rank and distance has at least $r+D-1$ outputs by Singleton.

## Exact failure law, no finite-field simulation

In characteristic $p$, write $j_i$ for the base-$p$ digits of $j$. The same integer stencil has exact distance
\[
\min_{m\le j<n}\prod_i (j_i+1).
\]
This is the weight-retaining principle of [Massey–Costello–Justesen](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf), applied to the nonwrapping input interval. Here is a digit-splitting proof. Write a nonzero word as $\sum_{a=0}^{p-1}X^af_a(X^p)$ and let $k$ be the smallest multiplicity at one among the nonzero $f_a$. Factoring out $(X^p-1)^k$ leaves $\sum_aX^ag_a(X^p)$. Modulo $(X-1)^p$ this is $h(X)=\sum_aX^ag_a(1)$, a nonzero polynomial of degree below $p$. If $h$ has multiplicity $t$ then the original word has multiplicity $pk+t$. The degree-$<p$ Vandermonde argument forces at least $t+1$ nonzero terms of $h$. Each comes from a different $f_a$ with multiplicity exactly $k$. Inducting on degree, and using disjoint residue classes of exponents, gives the lower bound $(t+1)\prod_i(k_i+1)$. Equality at any desired multiplicity $j<n$ follows by taking $(X-1)^j$: Frobenius factors it over its base-$p$ digits, producing exactly $\prod_i(j_i+1)$ terms with no collisions.

In particular, when $m<p<n$, the very first wrap in exponent labels produces the weight-two word $X^p-1$. More generally, the distance must drop to two whenever the interval $[m,n)$ contains a power of $p$. Thus ordinary binomial differences can attain the sharp universal line bound in large characteristic, but digit carrying precisely locates their loss of information in small characteristic.

## Distinct points give another interpretation

An extended [Reed–Solomon](https://epubs.siam.org/doi/pdf/10.1137/0108018) check matrix supplies the same optimal parameters up to $n=q+1$ over each field $\mathbb F_q$ (with the projective point at infinity). For any MDS check matrix with $D-1$ rows, take its unique dependency in each consecutive window of $D$ columns. The coefficient at either end is nonzero, since all $D-1$ columns are independent. These $r$ words form a basis by triangularity and use each output position at most $D$ times. This does not require the coefficients of overlapping windows to be the same. The integral binomial stencil is the confluent version with the *same* window rule throughout.
