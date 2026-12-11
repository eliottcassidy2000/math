# Counting distinct Heisenberg gauge fields at each hidden break

[Shannon's arbitrary central-twist classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797033445797109) supplies a conductor and a field-equivalence test. Together they give an exact census of **distinct fields**, not just twist presentations, for fixed adjacent Artin–Schreier roots. The associated one-branch global covers have an exact genus census as well.

Fix \(K=\mathbb F_p((T))\), \(a=T^{-r}, b=T^{-m}\), \(0<r<m\) prime to \(p\), and central equation \(\wp(z)=ay+f\), with \(\wp(x)=a,\ \wp(y)=b\). Keep \(x,y\) fixed. Write \(f_*\) for the optimal twist (zero if \(p\mid r+m\)) and
\[
 s_*=\begin{cases}m+r/p,&p\nmid r+m,\\m+r,&p\mid r+m.\end{cases}
\]
Then the last upper break is \(s(f)=\max(s_*,\mathrm{sw}(f-f_*))\), and two twists define the same field iff their difference in \(K/\wp(K)\) lies in \(\langle a,b\rangle\).

For real \(S\ge s_*\), put \(M=\lfloor S\rfloor,\ B(M)=M-\lfloor M/p\rfloor\). Then
\[
 \#\{L_f:s(f)\le S\}=p^{B(M)-1}.
\]
There are exactly \(p^{B(\lfloor s_*\rfloor)-1}\) fields attaining the minimum. A larger break \(n>s_*\) is attainable precisely when \(n\) is a positive integer prime to \(p\). Its number of fields is
\[
 (p-1)p^{B(n)-2}.
\]
Indeed \(K/\wp(K)\) has the reduced basis consisting of the constant and the \(T^{-j}\), \(j>0,\ p\nmid j\). For positive-power series, solve the Artin–Schreier equation by the convergent Frobenius geometric sum; negative divisible powers reduce down their Frobenius ray. A nonzero reduced primitive top pole cannot vanish. Thus the conductor ball through \(S\) has dimension \(1+B(M)\). It contains the two independent adjacent classes, since \(S\ge s_*>m\); dividing out their span and translating by \(f_*\) proves the formula. Incrementing by one admissible pole multiplies the cumulative count by \(p\). The fields are counted in a separable closure; they are Galois so distinct such subfields are not \(K\)-isomorphic.

For the global rational-function-field model take each twist in reduced polynomial form in \(T^{-1}\). Only \(T=0\) can ramify; it is totally ramified, so the constant field stays \(\mathbb F_p\). If \(g_*\) is the minimum genus, the field of last break \(s\) has
\[
 g(s)=g_*+\frac{p^2(p-1)}2(s-s_*).
\]
The first two upper breaks and all group sizes are fixed; after the second break the lower index grows at \(p^2\) times the upper index and the last group has order \(p\). This yields the difference of different exponents and hence the displayed genus increment via Riemann–Hurwitz. Consequently the same multiplicities count embedded covers with this marked adjacent pair at each genus. For the \(p=3,r=1,m=4\) instance the minimum \(13/3\) has 9 distinct local gauge fields; the next break 5 has 18. None of these changes the determinant, the adjacent fields, or the gauge-field degree.
