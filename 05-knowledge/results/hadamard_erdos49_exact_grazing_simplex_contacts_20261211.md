# Erdős #49: a marked simplex at the exact semiprime grazing threshold

The [grazing sieve](https://github.com/eliottcassidy2000/math/blob/fa146e112ca13c00107e3914982962e9f7ba3ea6/05-knowledge/results/erdos49_totient_rectangle_grazing_sieve_20261211.md) controls a continuous slab. At bounded slack, the slab is better read as a discrete two-coordinate simplex, with a real modulo-3 deletion on one of the first two sheets.

Let \(x<y\) be prime anchors, \(x\ge23\), \(W=y-x<x^{2/3}\), \(k=\lfloor\sqrt{x}\rfloor\), and \(\delta=4-(x\bmod 4)\in\{1,3\}\). Set
\[
W=2k+5+\delta+2e.
\]
The distinct semiprimes in the open strict totient rectangle are in bijection with the following filtered lattice points:
\[
j,r\ge0,\quad j+2r\le e,\qquad
s=k+2+j,\quad h^2=(s-1)^2-x-\delta-4r,
\]
where \(h^2\) must be a positive square and \(s-h,s+h\) must be prime. The corresponding integer is \(n=s^2-h^2\). If \(e<0\), no nonsquare composite qualifies.

**Proof.** At least three prime factors counted with multiplicity would force defect \(n-\varphi(n)\ge n^{2/3}>W\), and even composites have defect at least \(n/2>W\). Thus only prime squares and distinct odd-prime products remain. For \(n=(s-h)(s+h)\), \(\varphi(n)=(s-1)^2-h^2\) is divisible by four. The lower totient cut is exactly \(\varphi(n)\ge x+\delta\), hence \(s\ge k+2\) and \(\varphi(n)=x+\delta+4r\). The upper size cut for odd \(n\) is \(n\le y-2\), and \(n-\varphi(n)=2s-1\), giving \(j+2r\le e\). The other cuts are automatic. Reversing the construction proves exactness; the prime-factor pair determines \(s,h\) uniquely. The unfiltered simplex has \(\lfloor(e+2)^2/4\rfloor\) lattice points for \(e\ge0\).

**First gates.** On the \(x=3\bmod4\) sheet, the first possible width is \(2k+6\), with at most one distinct semiprime, necessarily \(y-2\). Example: \(x=191,y=223,n=221=13\cdot17\), with \(\varphi(n)=192\). On the \(x=1\bmod4\) sheet the putative first width \(2k+8\) is impossible. There \(n=y-2\), so for both factors above 3, primality of \(y\) forces \(pq\equiv-1\bmod3\); one factor is \(1\bmod3\), hence \(\varphi(n)\equiv0\bmod3\). But \(\varphi(n)=x+3\) would force \(x\equiv0\bmod3\). If one factor equals 3, \(n-\varphi(n)\ge n/3\); it is also impossible in this width at \(x>27\) under \(W<x^{2/3}\). For \(x\ge23\) in this sheet there is no remaining prime case with \(x\le27\). At the next width \(2k+10\), the contact \(j=1,r=0\) is eliminated for the same reason, and only \(j=r=0\) may survive; it gives \(n=y-4\). Example: \(x=1117,y=1193,n=1189=29\cdot41\), with \(\varphi(n)=1120\).

**Microscopic count.** When \(0\le e\le\sqrt k\), at each center \(j\ge1\) there is at most one square address. Indeed all candidate \(h^2\) are at least \(2k-2e+1\), while their interval length is at most \(2e\), less than the spacing between successive such squares for \(k\ge4\). The first center has at most \(1+\sqrt{2e}\) square addresses. So before any prime sieve, the number of candidates is bounded by \(e+1+\sqrt{2e}\) in this regime. No assertion of prime abundance between the anchors is required.

**Replay.** Exact totient sieve below 50,000: for each prime \(x\ge23\) and each integer \(e=-2,\ldots,15\), use the displayed width if it gives a prime \(y\le50000\) and \(W<x^{2/3}\). In 18,466 anchor rectangles all candidate lists matched direct totient enumeration after removing prime squares. This is a small-scale exact structural refinement of the #49 gluing, not a proof of prime maximality.
