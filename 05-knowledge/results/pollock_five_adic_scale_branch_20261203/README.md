# Dividing by 5 before testing the quaternion norm

The [trillion-seed proof](../pollock_trillion_seed_small_form_20261203/) certified seven positive octahedral terms above \(e^{4{,}927{,}520}\) off the zero class modulo 5. The new zero-class route below reaches \(e^{964{,}520}\); hence the former nonzero-class guarantee is now **universal above \(e^{4{,}927{,}520}\)**. The \(\pm1\) classes additionally pass at \(e^{918{,}020}\), leaving \(\pm2\) as the large-height bottleneck. The seven-term finite endpoint is unchanged.

Let \(O(u)=(2u^3+u)/3\), \(B(T)=2\sum_{v\in\{a,b,c\}}O(vT)\), and \(r=abc\). Choose \(T=2^k5^e\), \(e\ge1\). For each \(m_0\in\{r\bmod4,2\}\) separately, solve \(O(u_0)\equiv N-B(T)-4Tm_0\bmod16T\). At 2 the cubic lifts bijectively. At 5, the regular roots \(0\) and \(\pm1\) serve the corresponding target classes and lift through the 5-part of \(T\). So CRT gives a progression \(u=u_0+16Tj\), where \(0<u_0\le16T\).

The new step is to test the *quotient* \(M=r(N-B(T)-O(u))/(4T)\) modulo 5. As \(j\) varies its slope is \(-\frac{4r}{3}(6u_0^2+1)\bmod5\). The higher powers of \(j\) after division still have a factor of \(T\), hence a factor of 5. For \((29,33,49)\) at target residue 0 this slope is \(+1\); for \((33,37,41)\) at target residues \(\pm1\) it is \(-1\). Thus one of \(j=0,1,2\) gives \(M\equiv\pm1\bmod5\), with \(0<u\le48T\). The two quotient choices have \(M\equiv1,2\bmod4\), so their squarefree parts differ.

| Target | Coefficients | Required \(N/T^3\) interval | Scale ratio, max steps | \(L=\log M\) cutoff |
|---|---|---|---|---:|
| 0 mod 5 | 29,33,49 | (311123,334856) | \(5^{28}/2^{65}\), 72 | 643000 |
| ±1 mod 5 | 33,37,41 | (281171,351096) | \(5^{22}/2^{51}\), 13 | 612000 |

Start with the largest \(5\cdot2^k\) strictly below the lower scale edge \((N/\mathrm{hi})^{1/3}\). Each recorded ratio is greater than 1 and its cube is less than \(\mathrm{hi}/\mathrm{lo}\); its listed total power exceeds 2. The first crossing lands in the scale window, and at the indicated height the exponent of 2 remains nonnegative through all steps. The endpoint inequalities in the replay give \(e^L<m=M/r<a^3T^2\) at \(\log N>3L/2+20\). Thus a representation \(m=ax^2+by^2+cz^2\) gives the same six positive paired indices as in the preceding proof, and \(u\) is the seventh positive index.

The certified projective graph data \((\text{sites},\text{good},\text{state orbits})\) are \((80640,96,20160)\) and \((76608,96,19152)\). The lower rates for \(-\log_5 q\) are \(0.0007443\) and \(0.0007808\). The same collision, Euler and class-number estimates as in the trillion-seed proof apply without change, since \(M\) is still coprime to 5 and \(v_2(4M)\in\{2,3\}\). The four log ceilings in thousandths are \((-179320,-1068,-3704,-2321439)\) and \((-180251,-1212,-3800,-2062127)\). Both pass the same product test and decrease thereafter.

The modulus-five change removes the earlier explicit blind progression divisible by five. Combined with the existing twelve-prime small-form route, the \(e^{964{,}520}\) guarantee applies on more than 99.999933% of residue classes in the combined criterion. The complement is exactly \(2/5\) times the earlier miss fraction, by CRT. This calculation does not fill the global seven-term gap.

    node graph.js
    python3 witness.py
    python3 cutoff.py

The last command imports the identical `tailsieve.py` from the trillion-seed proof (included here for replay).
