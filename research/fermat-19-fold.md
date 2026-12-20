# Why the cycle of 19 loses four dimensions

**FINITE-EXACT.** At \(F_5=pq\), \(p=641,\ q=6700417\), the exceptional
unit cycle in the [27 derivative](fermat-flip-sites.md#the-exceptional-cycle-at-19)
is the partner of the root in the [pair with thirteen marks](fermat-two-thirteens.md#the-labels-on-the-odd-pair).
The factor \(1+T^5\) on that cycle can be seen by taking parity
across the large prime coordinate and retaining only **ten columns**
on the small one. The pair has unequal ranks. Counting marks alone
loses the distinction.

## A spatial formula for a time fold

Use \(P=F_5,\ H=\langle2\rangle,\ J=1+2^{16}\),
\(h(x)=\operatorname{popcount}(x-1)\bmod2\) on positive representatives.
Label each nonzero residue modulo \(q\) by \(\chi(x)\in\mathbb Z/6\)
with \(x^{(q-1)/6}=5^{\chi(x)(q-1)/6}\). Use the
[thirteen-cycle decomposition](fermat-marked-subtrace.md#thirteen-cycles-at-the-first-composite).
The six unit tripling cycles on doubling orbits are exactly the
six classes, each of length \(r=11167360\). We have
\[
 \chi(2)=\chi(3)=\chi(p)=0,\qquad \chi(J)=\chi(19)=3.
\]
Consequently \(J\) sends the cycle of 1 to that of 19.

For \(a\ne0\bmod p\) define
\[
 \sigma_i(a)=\bigoplus_{\substack{x\bmod P\\x=a\bmod p\\
                       \chi(x\bmod q)=i}}h(x),
\]
where a class excludes zero. Since the number of terms is
\((q-1)/6=1116736\), even, and \(h(2x)=1+h(x)\),
we have \(\sigma_i(2a)=\sigma_i(a)\). The ten columns are
\(\sigma_i(3^v)\), \(0\le v<10\), since 3 generates the group
modulo \(p\) and 2 has order 64 there.

For any unit \(u\) in class \(i\), the fold of its time word is
\[
 \boxed{\quad\sum_{j=0}^{r-1}h(u3^j)T^j
       \equiv\sum_{v=0}^9\sigma_i(u3^v)T^v
              \pmod {1+T^{10}}.\quad}                            \tag{1}
\]
Indeed for exponents \(j=v+10l\) move each representative along
its doubling orbit until its first coordinate equals \(u3^v\bmod p\).
The shift is unique since 2 has the same order at \(p\) and \(P\).
These adjusted representatives are distinct and exhaust the fiber
by the counts. Modulo \(p\), \(3^{10}\) is an odd power of 2, so
the height correction is \(l\bmod2\). Its total is zero because
\(r/10\) is divisible by four.

## A second fold detects the missing modes

The table gives the ten coefficients in increasing order and
then the XOR of the first and second halves.

| Class | Modulo \(1+T^{10}\) | Modulo \(1+T^5\) |
|---:|:---:|:---:|
|0|1100110000|01001|
|1|0011001111|01001|
|2|1000000100|10100|
|3|1000010000|00000|
|4|0010010101|10001|
|5|0111111011|10100|

Only class 3 vanishes on the nontrivial fifth roots.
Indeed \(1+T+\cdots+T^4\) is irreducible over the binary field
since 2 has order four modulo 5. None of the nonzero rows in
the last column is a multiple. For class 3 the first fold is
\(1+T^5\) itself, so the roots are simple. Since
\(19=3^{407}\bmod641\), (1) gives \(T^3(1+T^5)\) at 19.
The four extra zeros each add **one** to the multiplicity in
the derivative, whose multiplier already vanishes twice at these
roots. The [full-period gcd](fermat-flip-sites.md#the-exceptional-cycle-at-19)
excludes further losses elsewhere. The folds alone only inspect
the indicated roots.

## Computing the six rows and a general sum rule

The first \(k=32\) binary digits of \(x/P\) form \(x-1\) because
\(\lfloor 2^k x/P\rfloor=x-1\). For each digit rotate the
first coordinate to \(a'=2^j a\bmod p\), \(0\le j<k\).
The second coordinate retains its class. In the list \(a'+ps\),
\(0\le s<q\), the next digit is one just for
\(s\ge (q+1)/2-[a'>p/2]\). Its class is that of
\(s+a'/p\bmod q\) because \(\chi(p)=0\).
One table of prefix XORs of six-bit class indicators therefore
suffices. The complete interval has zero XOR, so a wrapped
interval uses the same two endpoint reads.

**PROVED.** For any coprime odd \(p,q>1\) with \(pq=2^k+1\)
and \(k\) even, the XOR of the heights of \(a+ps\) over
\(0\le s<q\) with \(q\nmid a+ps\), \(0<a<p\), is
\[
              h(qa)+h(q[a/q]_p).
\]
Here the brackets give the positive representative. In fact for
\(D=2,4,\ldots,2^k\), summing \(\lfloor D(a+ps)/(pq)\rfloor\)
over all \(s\) gives \(\lfloor Da/p\rfloor+(D-1)(q-1)/2\)
by permuting the residues \(Ds\bmod q\). XOR over the digits
cancels the second term. Removing the sole multiple of \(q\)
gives the formula. This checks the XOR of the six rows on every
column without using character counts.

Run the [checker](../04-computation/experiments/fermat_19_fold.py)
to build the table, test all 640 columns and compare the exceptional
row with one direct time fold.

    python3 -B 04-computation/experiments/fermat_19_fold.py

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
0 1100110000 01001
1 0011001111 01001
2 1000000100 10100
3 1000010000 00000
4 0010010101 10001
5 0111111011 10100
19: exponent, row 407 0001000010
all 640 spatial columns and the direct fold at 19 agree

5877f9ac1a18cdadae0ac27c4aea9b517dcdd54b74ebd02ca194068c8954a4b6 fermat_19_fold.py
f886b271a5b577da877784302377609d35d99ab6cc92cb91312a69df71a08d09 stdout
```

</details>
