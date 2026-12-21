# Every represented norm fiber has a one-unit optimal observer

Extend [the norm-one blind kernel](gauss-hodge-dyadic-quadratic-norm-one-false-lift-blind-kernel.md) to every unit norm fiber at precision 2^e, e≥4. Put R=(Z/2^e)[t]/(t²−d), d∈{−1,3,±2,±10}. For a prescribed residue n, let V_n={u∈R^× : Norm(u)=n}.

* For either odd d, every nonempty V_n contains a unit with odd t-coefficient, so a single marked unit reads the entire automorphism.
* For even d, the represented odd norms are exactly n≡1 or 1−d mod 8. In the 1−d class, **every** member has odd t-coefficient and reads the entire automorphism. In the 1 class, **no** member sees the two blind top bits, and one member with t-coefficient exactly 2 attains the full observable quotient.

Proof. For t↦a+bt, the change in x+yt is y(a+(b−1)t). An odd y is invertible and reads both parameters. If d is odd and a given unit has y even, its x is odd; multiply it by the norm-one unit t for d=−1, or by 2+t for d=3. In both cases its new t-coefficient is odd, and the norm stays n.

If d is even, x is necessarily odd for a unit. Reducing x²−dy² mod 8 gives 1 for y even and 1−d for y odd. These are distinct modulo 8. Conversely for n≡1−d choose y=1 and solve x²=n+d; for n≡1 choose y=2 and solve x²=n+4d. The right sides are 1 mod 8, and every such odd residue is a square at the prescribed precision. At y=2 an automorphism fixes the probe iff b≡1 mod 2^(e−1), with a unrestricted. All even-coefficient units have precisely that common blind subgroup. Thus the mod-8 choice of norm fiber either exposes or hides both top bits, and higher norm digits never change the observer budget.

This is a finite quadratic coefficient-ring distinction, not an observation claim for geometric cycles.
