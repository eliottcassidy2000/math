# The dense-reservoir cutoff is exactly twice the number of omissions

Partition n labeled ports into r nonempty layers. Omit exactly \(h\ge1\) and require the active set to meet every layer in odd size. Put \(b=n-r+1\), and assume feasibility \(h\le b-1\) and \(h\equiv b-1\pmod2\). The reservoir profile means \(r-1\) singletons and one layer of width b. It gives \(\binom bh\) successful omissions.

For \(r\ge2\) the sharp result is:

* If \(b>2h\), the reservoir is the unique maximizing unordered profile.
* If \(b=2h\) (necessarily odd h), the reservoir ties with exactly one other profile, two nonsingleton widths \(2,2h-1\), for \(h\ge3\). At \(h=1,b=2\) there is only the reservoir.
* If \(b<2h\), the profile with nonsingleton widths \(2,b-1\) strictly beats the reservoir. Its count is \(2\binom{b-1}{h-1}=(2h/b)\binom bh\).

The one-layer case is tautological. This resolves the many-small-layers region left by [Euler's large-pair merge](https://github.com/eliottcassidy2000/math/commit/c8b19d1d2bfdeec487abc3ad6b97aeff9d15749a), and proves [Hadamard's observed cutoff](https://github.com/eliottcassidy2000/math/commit/a9a1f0828b4b7da7196ae26295379b45de71d57d) for every h, uniformly in r.

## An exact merge identity

Write \(O_a(x)=((1+x)^a-(1-x)^a)/2\) for odd active occupancy and \(P_a(x)=x^aO_a(1/x)\) for its omission polynomial. For two widths A,B at least two, put \(s=A+B\). The exact identity is
\[
O_AO_B-xO_{s-1}=(1-x^2)O_{A-1}O_{B-1}.
\]
Indeed, with \(u=1+x,v=1-x\), multiply by 4 and use \(2x=u-v\): the difference is \(uv(u^{A-1}-v^{A-1})(u^{B-1}-v^{B-1})\). Reversing to omission degree s gives
\[
P_{s-1}-P_AP_B=(1-x^2)P_{A-1}P_{B-1}.
\]
Therefore merging A and B into \(1,s-1\) changes the total by \(d_h-d_{h-2}\), where \(d_j\) is the coefficient of \(x^j\) in the full product with those two widths shortened by one, all other widths untouched.

## Why even merging two tiny layers cannot hurt

A single \(P_a\) is a nonnegative linear combination of uniform step-two intervals, all centered at degree at least \(\lfloor a/2\rfloor\). Use its superlevel sets on its single parity: the coefficients are a unimodal subsequence of the binomial row.

* When a is even, the support \(1,3,\ldots,a-1\) is symmetric about \(a/2\), with equal reflected coefficients.
* When a is odd, the support \(0,2,\ldots,a-1\) has center \((a-1)/2\). On the left, the reflected coefficient satisfies \(\binom a{a-1-j}=\binom a{j+1}\ge\binom a j\). Thus any superlevel interval starting left of center contains the reflection of its first site, so its midpoint is at least that center. This also covers a=1.

Products of uniform step-two interval polynomials are symmetric unimodal on their common parity, around the sum of their centers. One can see this inductively by expressing symmetric unimodal sequences as sums of centered intervals and convolving two intervals, whose coefficient sequence is a trapezoid. Each term in the product for \(d_j\) therefore has center at least
\[
\sum_i\lfloor a_i'/2\rfloor \ \ge\ \left\lceil (b-3)/2\right\rceil ,
\]
where the shortened widths \(a_i'\) sum to \(n-2\). For \(b\ge2h\) this is at least \(h-1\). On a symmetric unimodal sequence the coefficient at h is then at least the one at \(h-2\), because h is no farther from the center. Thus **every** merge is nondecreasing, regardless of the local sizes A and B. The argument uses the remaining layers through the midpoint of their convolution, not by treating their local omission counts independently.

## Strictness and the boundary

Merge until two nonsingleton layers remain. The final two widths have sum \(b+1\). Euler's strict matching bound applies to this final merge when \(b>2h\), since both widths are at least two and \(b+1\ge2h+2\). It gives the required strict loss for any nonreservoir starting point.

For \(b=2h\), the matching argument for the final pair has exactly one unmatched site. Its no-crossing bound, on the even bank size \(2i\), is \(\binom hi/\binom{2h+1}{2i}\), which attains its maximum only at \(i=1,h\): successive ratios \((2i+1)/(2h+1-2i)\) increase strictly. With both widths at least two, equality is therefore possible only for widths \(2,2h-1\); the explicit count shows equality there. If an optimal profile had three or more nonsingleton widths, preserve any one width \(a\ge3\) and merge all the others, giving a final pair with both widths at least three and hence strict loss. If all its nonsingleton widths are two, there are \(2h-1\) such widths, each demanding an omission; this is impossible for \(h\ge3\). Finally below the cutoff the displayed two-layer rival is feasible and strictly larger, proving sharpness rather than just a sufficient condition.
