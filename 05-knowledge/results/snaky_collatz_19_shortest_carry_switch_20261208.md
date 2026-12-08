# The first complete mod-19 carry switch on the Snaky honeycomb

This joins the [actual Snaky placement honeycomb](snaky_nonbacktracking_collatz_lift_20261208/README.md), the [19-type fork chart and Ramanujan host](snaky_hex_even_collatz_ramanujan_20261207/README.md), and the [independent 2-adic legal address](marked_observer_moves_collatz_27_20261208.md). The 19 fork types and the 19 arithmetic addresses are still distinct. The new bridge is a family of finite **closed walks on the placement subgraph** that can choose any next 19-adic digit, while leaving the previous digit and the affine slope unchanged. These are not moves of the Maker–Breaker game.

## 1. Length 24 is the first switch on the identity rail

Use the three honeycomb matchings with displacements \(0,e_1,e_2\). Starting on the left with incoming color 0, let each shortcut even step E turn by \(-1\) and each odd step O by \(+1\) around the colors. A word of length k with s odd steps has slope \(3^s/2^k\). A closed walk requires even k and \(2s-k\equiv0\bmod3\). Because \(3=2^{13}\bmod19\) and 2 has order 18, slope one modulo 19 requires \(13s-k\equiv0\bmod18\). Together these imply \(k\equiv0\bmod6\) and \(s\equiv0\bmod3\).

Below 24, the only candidates \((k,s)\) are \((6,6),(12,12),(18,0),(18,18)\). Each has only one branch word. Hence **no two distinct closed words can preserve the slope and both act as the identity modulo 19** at a shorter common length. The equal-count requirement is substantive: it preserves the exact rational slope, not just its reduction. At length 24 the first flexible case has s=6.

Among the \(\binom{24}{6}\) words, exactly 3,388 close in shore, color **and actual displacement**; 244 of those act as identity modulo 19. Write the affine map as \((3^6x+C)/2^{24}\). For these 244 words \(C\equiv0\bmod19\). The frequencies of \(C/19\bmod19\), in order 0–18, are
\[
 (8,19,20,11,20,12,12,10,16,11,17,10,10,10,11,13,11,12,11).
\]
In particular **all nineteen second digits occur**. Given a source modulo \(19^2\) and any desired target above its same first digit, one of these 24-step words gives precisely that target. Two visibly simple members are \(E^{18}O^6\) and \(O^6E^{18}\), but these two alone are poor candidates for a first-digit switch: \(E^{18}\) itself is already identity mod 19, and commuting it across \(O^6\) only changes the carry at depth two. A useful pair puts \(E^6\), not \(E^{18}\), on opposite sides of \(O^6\), then appends the **same** \(E^{12}\) to both to set the common slope to 1 modulo 19.

Replay of the finite certificate (0 is E and 1 is O):
~~~js
const D=[[0,0],[1,0],[0,1]], v=Array(19).fill(0);
let closed=0;
function scan(i,s,c,x,y,C){
  if(s>6 || s+24-i<6)return;
  if(i===24){
    if(c||x||y)return;
    closed++;
    if(C%19===0)v[C/19]++;
    return;
  }
  for(let b=0;b<2;b++){
    let d=(c+(b?1:2))%3,sign=i%2?-1:1;
    scan(i+1,s+b,d,x+sign*D[d][0],y+sign*D[d][1],
         b?(3*C+2**i)%361:C);
  }
}
scan(0,0,0,0,0,0);
if(closed!==3388 || v.join()!=="8,19,20,11,20,12,12,10,16,11,17,10,10,10,11,13,11,12,11")throw Error("census");
~~~

There is a shorter **nonidentity** switch, which shows why the identity condition matters. At length 10 the two closed words `1111011110` and `1011110111` have eight odd letters and numerators 7345 and 11639. They agree modulo 19 as affine maps, but their numerator difference is \(4294=19\cdot226\), not divisible by \(19^2\). Another such pair is `1110111101` and `0111101111`, whose numerators are 8249 and 14690. These are the only pairs at length 10 (group the ten closed words by odd count and numerator mod 19). This is the first length with a nonidentity switch: below 10 only the two single-color length-six loops close and those have different slopes. So the three thresholds are **6 for closure, 10 for a hidden carry between matching views, and 24 for full control without moving the first address**.

## 2. A recursive carry switch at every depth, using only forward words

Let \(A=E^6\), \(B=O^6\), so \(A(x)=a x,\ B(x)=b x+(b-1)\) with \(a=1/64,\ b=729/64\). Each lap closes the actual honeycomb walk from the marked state. In ordinary function notation \(A\circ B-B\circ A=(a-1)(b-1)\). The difference has 19-adic valuation one. Append \(A^2\) after both chronological words AB and BA. The resulting words \(P_0,Q_0\) have common slope \(\alpha=729/2^{24}\equiv39\bmod361\). Their intercept difference has valuation one, and \(v_{19}(\alpha-1)=1\).

Define new equal-length, equal-odd-count choices by chronological concatenation:
\[
 P_{j+1}=P_jQ_j,\qquad Q_{j+1}=Q_jP_j.
\]
Their common slope is \(\alpha^{2^{j+1}}\). For two affine maps of common slope \(u\) the difference between the two composition orders is, up to sign, \(u-1\) times the intercept difference. Here \(v_{19}(\alpha^{2^j}-1)=1\) by the elementary odd-prime lifting formula. Consequently the switch at stage j changes **exactly digit \(j+1\)** (digits numbered starting at zero), preserving all lower digits and the exact affine slope. Every one of these words is a concatenation of genuine geometric laps.

For filling all lifts modulo \(19^k\), take banks \(j=0,\dots,k-2\), each of 18 stage-j words; choose \(r_j\) of the 18 to be \(Q_j\), with \(0\le r_j\le18\), using a fixed internal order. Each choice shifts the relevant digit by \(r_j\) times a unit because the later slope factors are \(1\bmod19\); higher banks cannot change the lower digits. Choose the banks from low digit to high. Thus the \(19^{k-1}\) settings give a **bijection** to the entire residue fiber above any fixed input mod 19. The total word length is \(432(2^{k-1}-1)\); the census in §1 is much shorter for \(k=2\). The whole bank keeps both length and number of odd steps constant. This is a forward, explicitly nested alternative to finding elements of a finite permutation group by taking inverses.

There is a genuine integer statement. For each chosen word of length L, [parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) supplies one legal input residue mod \(2^L\). Combine it with any prescribed input mod \(19^k\) by CRT; every sufficiently large member of that progression follows the actual Collatz steps and reaches the selected target residue. Different branch words need not be legal at the **same** starting integer; at equal L they prescribe different parity addresses. Residue control is not control of integer descent or an integer cycle.

## 3. The full modular group, and why 5 and 7 accompany 19

At modulus \(p^k\) for \(p=5,7,19\), the two six-step lap maps generate exactly
\[
 \{x\mapsto ux+c:\ u\in\langle a\rangle,\ c\in p\mathbb Z/p^k\mathbb Z\}.
\]
The order of a modulo p is respectively 2, 1, 3; the first lifted order gains exactly a factor p at each level since \(v_p(a^{\mathrm{ord}_p(a)}-1)=1\), checked using \(2^{12}-1,\ 2^6-1,\ 2^{18}-1\). The multiplier b lies in the principal subgroup because \(b-1=5\cdot7\cdot19/64\); that subgroup lies in \(\langle a\rangle\). Choose r with \(a^r=b\) to obtain the pure translation \(B\circ A^{-r}\) by \(b-1\). It generates all translations in \(p\mathbb Z/p^k\mathbb Z\). Conversely no generated word can escape the displayed group. The finite words using inverses can be rewritten as all-forward words modulo the stated modulus, since both lap maps are permutations of finite order. At 19 this gives group size \(3\cdot19^{2k-2}\).

The same group claim works simultaneously on \(5^i7^j19^k\) for positive exponents: the three local orders of a are coprime, so both its cyclic slope group and the translation group are full CRT products. Thus removing 19 from the old Ramanujan host can leave the Fibonacci/Pell periods unchanged while deleting precisely this independent order-three rotation on its residue rail. At 19 alone, the complete orbit split for the two lap maps is one fiber above 0 and six separate orbits above triples of nonzero first digits. Keeping the first digit fixed but changing every higher digit is exactly the smaller forward switch built above. This has no implication for the missing pairs in an actual Snaky strategy.
