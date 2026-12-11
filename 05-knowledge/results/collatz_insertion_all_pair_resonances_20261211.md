# All pairwise short-block resonances, including the even-length barrier

**Proved in the controlled movable-short endpoint scan.** Let \(h<h'\) be two *fixed* positive short-block lengths, \(d=h'-h\), \(g=\gcd(h,h')\), \(A=2^{90}\), \(B=3^{43}\), and \(G=A^2-B^2\). In the same phase model as the [length separation theorem](hadamard_collatz_insertion_lengths_joint_extreme_law_20261211.md), a near hit of each length at the same position (or the longer at a fixed later position) can share a positive intensity at the \(1/J\) threshold **if and only if**
\[
 \begin{cases}
     2(A-B)\mid d/g,&g\text{ odd},\\
     G\mid d/g,&g\text{ even}.
 \end{cases}
\]
In particular there is no mixed-parity resonance; for two even lengths the first possible gap is \(2G\), attained by lengths \(2,2+2G\). The previously identified one-short gap \(2(A-B)\) is the case \(g=1\). A finite menu may therefore have diameter much greater than \(A-B\) and still have independent limiting minima, provided it contains no resonant pair. The criterion is not a limit for menus whose lengths grow with the sample.

## 1. Cancel the common geometric factor before reading the odd phase

Write \(V_n=(A^n-B^n)/(A-B)\), so the binary congruence in the length theorem uses \(U_n=V_n/B^{n-1}\). Let \(e_1=e_{j,h}\), \(e_2=e_{j+s,h'}\) at a fixed offset \(s\ge0\). For sufficiently deep \(j\) in the controlled scan, both \(X_i=e_i/M_i\le O(1/J)\) force exact equality
\[
                  B^d V_h e_2=B^{2s} V_{h'} e_1.
\]
This follows by clearing the fixed odd denominators in the smaller binary modulus exactly as in the original separation theorem: for fixed \(h,h',s\) the difference is a multiple of that modulus with magnitude \(O_{h,h',s}(1/J)\) times it. The same argument uniformly excludes forbidden pairs up to the logarithmic separation of that theorem by keeping the old \(O(A^{2s}/J)\) cutoff.

By \(V_{m+n}=A^m V_n+B^n V_m\) and coprimality with \(AB\), the Euclidean algorithm gives \(\gcd(V_h,V_{h'})=V_g\). Thus the exact positive solutions are
\[
 e_1=P_s w,\qquad e_2=Q_s w,\qquad
 P_s=B^{\max(d-2s,0)}V_h/V_g,\quad
 Q_s=B^{\max(2s-d,0)}V_{h'}/V_g ,
\]
where \(w\) is a positive integer and \(P_s,Q_s\) are coprime odd integers. On the literal fork all \(e_{j,h}\) are units modulo \(G\) (checked below for \(Z_0\)), and the odd phase at the second position is \(B^{2s}\) times the first since \(A^2\equiv B^2\bmod G\). Therefore the exact necessary odd congruence is \(Q_s\equiv B^{2s}P_s\bmod G\). Conversely, this congruence and \(\gcd(P_s,Q_s)=1\) make both factors units modulo \(G\) and determine one compatible class for \(w\) modulo \(G\). Since
\[
                  V_{h'}-B^d V_h=A^h V_d,
\]
the odd phase test is precisely \(G\mid V_d/V_g\), regardless of \(s\). This is why reducing the length difference modulo \(A-B\) *before* canceling can miss a genuine restriction.

## 2. Read out the two prime-power families

The odd factors \(A-B\) and \(A+B\) are coprime. At an odd prime \(p\mid A-B\), the geometric valuation is \(v_p(V_n)=v_p(n)\); at \(p\mid A+B\) it is zero for odd \(n\) and \(v_p(A+B)+v_p(n)\) for even \(n\), by the elementary lifting-the-exponent identity. Hence the minus factor requires \(A-B\mid d/g\). The plus factor forces \(d\) even. If \(g\) is odd, this is sufficient for the plus factor; if \(g\) is even, it further requires \(A+B\mid d/g\). This gives exactly the stated criterion. In the even case \(d\ge2G\); for \(h=2,d=2G\) the gcd is two, so equality is attained.

For a finite menu with no resonant pairs, replace the odd exclusion in the old block proof by the full criterion above. At a close pair of positions, the smaller-modulus estimate forces equality, the criterion forbids it, and the conditional estimates at larger separation are unchanged. Hence the independent exponential minima hold for every such menu. In particular any fixed menu of even lengths all lying in an interval of diameter less than \(2G\) passes, despite gaps vastly beyond the old general cutoff.

## 3. The resonance really supplies simultaneous hits

Fix an allowed pair and \(s\ge0\). At the deeper mesh \(M_2/M_1=A^{2s+d}\), the high coefficient \(e_2\) is uniform on a single progression modulo the fixed low binary modulus times \(G\), as in the phase bijection. Dividing it by the odd unit \(Q_s\) at the binary place gives one allowed class for \(w\); \(P_s w\) then satisfies the lower binary congruence by the exact relation. This holds unchanged with the extra bit for an odd physical start. The odd class was checked above. The simultaneous-hit condition becomes
\[
           0<w\ \le\ \frac1J\min\!\left(\frac{xM_1}{P_s},\frac{yM_2}{Q_s}\right).
\]
For fixed \(x,y>0\), the endpoints lie below their full moduli for large \(J\), so least-positive representatives need no wrap. Counting the mesh class and dividing by its full size at \(M_2\) gives
\[
 \Pr(X_1\le x/J,\ X_2\le y/J)
   =\frac1J\min\!\left(\frac{x}{P_s A^{2s+d}},\frac{y}{Q_s}\right)
      +o(J^{-1}).
\]
The numerical mesh is \(o(1/J)\) under the same initial discard, and the result transfers to uniform finite long counts using the terminal phase bound there (or choose the terminal phase \(\le R/J^2\)). This proves a shared-event intensity, not the entire cluster law when resonant lengths coexist.

Exact integer controls (including a small artificial base with the same prime structure):
~~~js
const gcd=(x,y)=>y?gcd(y,x%y):x;
const assert=x=>{if(!x)throw Error("resonance check");};
const A=2n**90n,B=3n**43n,G=A*A-B*B,M=3n**15n,x0=11442035n;
const D=5064803067389818908286079719491245657566277740295541179n;
assert((G*x0-D)%M===0n&&gcd((G*x0-D)/M,G)===1n);
function control(A,B,N){
 const G=A*A-B*B,V=[0n];for(let n=1;n<=N;n++)V.push(A*V[n-1]+B**BigInt(n-1));
 for(let h=1;h<=N;h++)for(let k=h+1;k<=N;k++){
  const d=BigInt(k-h),g=gcd(BigInt(h),BigInt(k));
  assert(gcd(V[h],V[k])===V[Number(g)]);
  const raw=(V[k-h]/V[Number(g)])%G===0n;
  const rule=(d/g)%(g%2n?2n*(A-B):G)===0n;
  assert(raw===rule);
 }
}
control(8n,3n,180); // G=55: includes both first odd and even resonances
control(16n,9n,240);
~~~

**Either order of positions.** The same proportionality formulas hold for a signed fixed offset \(s\), after clearing the negative power of \(B\) if necessary. The test \(G\mid V_d/V_g\) is unchanged. Use whichever mesh is deeper for the single progression count. The symmetric intensity formula for either order is
\[
 \frac1J\,\frac{\min(xM_1/P_s,\ yM_2/Q_s)}{\max(M_1,M_2)}+o(J^{-1}),
 \qquad M_2/M_1=A^{2s+d}.
\]
This also proves the odd exclusion in both directions needed for the finite-menu block argument.
