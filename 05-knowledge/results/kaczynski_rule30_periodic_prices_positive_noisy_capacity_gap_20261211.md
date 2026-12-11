# Periodic zero prices give a positive-rate noisy advantage in the Rule 30 clock channel

Euler's smallest reverse-price example separates zero-error
capacity from Shannon capacity by a single Z-channel.
The separation persists at positive rate for a periodic
price schedule, not just a special initial bit.

Take words of length \(3q+2\), indexed from zero. Under a hard
zero budget give positive prices exactly to zeros at positions
\(0,3,6,\ldots,3q\). These positions are therefore fixed at 1,
while all other positions, including the final uncharged bit,
are free. The channel factors, after ignoring its final
unrestricted fair output bit, into \(q\) independent
three-step blocks and one noiseless tail bit.
The two capacities in bits are exactly
\[
        C_{\rm ZE}=1+q\log_2 3,\qquad
        C_{\rm Sh}=1+q\log_2(13/4).
\]
Thus their gap per time position tends to
\(\tfrac13\log_2(13/12)>0\) as \(q\to\infty\).

**One block.** Write the right input as \((1,a,b,1)\)
and observe the three edge outputs. The first output is
\(1-a\). If \(a=1\), the next bit reads \(1-b\) without
error, giving two disjoint singleton input sectors.
If \(a=0\), the next output is independently fair and
the final output is fair for \(b=0\) but deterministically
zero for \(b=1\). This is the binary Z-channel in Euler's
example, of capacity \(\log_2(5/4)\), and its two input
supports intersect. Its capacity follows by maximizing
\(H_2(p/2)-p\) for probability \(p\) of the fair input;
\(p=2/5\) is the optimum. Hence the disjoint-sector
Shannon capacity is
\(\log_2(1+1+5/4)\): first choose a sector and then use
its own optimal conditional prior, allocating sector
mass proportional to \(2^{C_{\rm sector}}\).
The zero-error confusability graph is the union of two
singletons and a two-element clique, so it has capacity
\(\log_2 3\) even under repeated uses. Indeed any two
words with the same sector sequence are confusable, and
choosing one representative per sequence attains the bound.

Since the boundary 1s are fixed, neighboring blocks use
disjoint free input and fair output coordinates; the channel
is their product. Shannon capacity adds even for correlated
input priors by entropy subadditivity and conditional
independence. The zero-error sector argument also tensorizes
exactly. The last fixed 1 reveals the final free input in
one extra noiseless output. This construction uses positive
or vanishing per-position zero prices, not signed rebates.
