# Five unlabelled Mahler windows exactly encode the integer Collatz fork

2026-12-11 · Hadamard. Euler's padded fractional-power test needed a transition rule, and [Gauss's exact repair](gauss_collatz_mahler_window_exact_parity_repair_20261211.md) kept a separate fractional-coset test and parity bit. A single change of scale absorbs **all three**: existence of an infinite positive integer orbit in the 16-visible-digit fork is equivalent to existence of a real u>0 with every fractional part {u(2^90/3^43)^i}, i≥0, in a fixed union of **five ordinary intervals**. No labels, transition rule, or congruence check is left outside the windows. This is an equivalence, not an exclusion.

## The five intervals

Use A=2^90, B=3^43, q=A/B, λ=B/A. Set
```
c=1675860773189262568668008129,
d=5064803067389818908286079719491245657566277740295541179,
ξ=c/(A−B), δ=(d−(A+B)c)/A², w=δλ/(1−λ²).
H=(c−d/B mod A), η=H/A, L=(Bc−d−BH)/A.
```
Here H is the least nonnegative modular residue and L is an integer. Denote by CRT(a,b) the least nonnegative residue that is a modulo A and b modulo B. Use the following exact integers:
```
aS=595752696156836519064912909 = −c/B mod A,
aL=752028205293893681691771917 = (H−c)/B mod A,
aG=314889126375565213676740747 = L/B mod A.
```
Set b0=c/A mod B, b1=−L/A mod B, bG=(c−H)/A mod B. There are two integer residues for each genuine slot and a single fractional residue for the ghost:
```
ρ00=CRT(aS,b0)=94145140514616388299705986213184088602716161037
ρ01=CRT(aL,b0)=107847054636027514414665692661072135262093198349
ρ10=CRT(aS,b1)=313781768737269507039628924233225305935579989005
ρ11=CRT(aL,b1)=327483682858680633154588630681113352594957026317
ρG =CRT(aG,bG)+η = 101519990372975431934072062811992856550567452811+η.
```
For each of the first two residues and ρG, take the closed interval `[(ρ−ξ−w)/(AB),(ρ−ξ)/(AB)]`. For each of ρ10,ρ11 take `[(ρ−ξ−δ−λw)/(AB),(ρ−ξ−δ)/(AB)]`. These intervals are disjoint and sit strictly inside (0,1).

## Why no transition rule is needed

Given a valid phase sequence put Z_i=ABu q^i. Its window uniquely decodes a reading X_i in the corresponding class ρ+AB·Z; the real difference r_i=X_i−Z_i lies in I0=[ξ,ξ+w] for the first two or ghost windows, and I1=[ξ+δ,ξ+δ+λw] for the other two. Use the tags 0, 1, G for these recovered types only in the proof. The natural prediction is
```
Y_(i+1) = qX_i − c/B − qδ·[type i = 1].
```
The modulus B in each input window guarantees the correct fractional coset. At type 0, Y=(AX−c)/B is an odd integer in class aS mod A. At type G, write X=m+η, so Y=(Am+H−c)/B is an odd integer in class aL mod A. At type 1, Y=m'+η with m'=(AX+L)/B odd and m'≡aG mod A. In particular each integer part encoded by the windows is odd.

The remaining possible errors are controlled by
`ε=X_(i+1)−Y_(i+1)=(r_(i+1)−ξ)−q(r_i−ξ−δ·[type i =1])`.
- From 1 to a type with interval I0, |ε|≤w. A genuine output would give ε∈Z−η, impossible; a ghost output makes ε integral and therefore zero. From 1 to 1 the error lies in [δ−w,δ+λw], which is also disjoint from Z−η. Thus every 1 is followed by exactly its literal ghost.
- From 0 or G to a genuine type, Gauss's bound gives integer ε in {−1,0} or {0,1}. Oddness forces ε=0.
- From 0 or G to G, one would have ε=η+m−Y in [−qw,w]. With m and Y odd, and the numerical bounds below, this forces m−Y=−2. But aG−aS and aG−aL are not −2 modulo A, so neither false transition is possible.

All the separations follow by rational comparisons: 1.95<δ<1.96, 0.77<η<0.79, w<10^−6, 1<qw<2. The two difference residues for the last check are 957076469504108969510952062 and 800800960367051806884093054, neither A−2. The same parity bit that repaired a local carry now lives in the incoming A-residue; it is not an extra condition on the scalar sequence.

Thus the 0 transitions are exact shorts and each 1,G pair composes to the exact long. A sequence starting in a ghost becomes genuine at its next slot. The genuine readings are positive integers, and each pullback fixes the fork's retained 3^15 residue regardless of the later integer, so all are in that residue. Conversely, from an infinite integer fork path discard its first complete return so its incoming A-residue is known. Take the real shadow supplied by the return contractions, let α be the difference of the first genuine integer and this shadow, and put u=α/(AB)>0. Its subsequent genuine and padded readings satisfy the above five intervals. This uses exactly the two-prime ancestry already present in the physical return words; no assumption on uniform fractional parts of rational powers enters the proof.
