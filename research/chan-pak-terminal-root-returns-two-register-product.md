# Terminal Chan–Pak attachment returns to a two-register interface

In [the asymmetric terminal attachment](https://github.com/eliottcassidy2000/math/blob/280dc5ca7578338652dccb251938d9f4b02c294f/research/gauss-chan-pak-anchor-terminal-module-retains-asymmetric-carry.md), put B=O+E+P so the appended module U reads hA+fB, where h=H(U) and f=F_2(U). Keep the same old anchor a marked. Apply the operation again: every old vertex except a, **including the entire first module**, beats the next module, while the next module beats a. Hence several attachments are literally one attachment of the ordered join of their modules. On such a join h and f both multiply: a spanning path crosses blocks in their forward order, and each of the two labeled slots concatenates its paths from the two blocks independently, including empty parts. The exact returning two-register state and scalar read are therefore
```
(A,B) -> (hA,fB),       after at least one module H=A+B in the updated coordinates.
```
This returns in the new two-register terminal language, not in the old four-register gap language or with a moved anchor. Strongness persists whenever the original prefix was strong, with at least two vertices: the old anchor reaches every new module through an old non-anchor vertex and each new vertex returns to the anchor.

For a singleton module h=1,f=2, so the full tower is H_j=A+2^j B for j≥1. Across any two consecutive rungs gcd(H_j,H_(j+1))=gcd(A,2^j B)=gcd(A,B), because A is odd. For a primitive pair A,B this goes further:
```
gcd(H_i,H_j)=gcd(H_i,2^(j−i)−1),  1≤i<j.
```
Subtract 2^(j−i)H_i and use gcd(H_i,A)=1. The concrete strong prefix with a single gap of size two has (A,B)=(1,4), giving 9,17,33,65,...; the 17 comes after two singleton attachments as in the original two-vertex module.

Every such primitive tower with B>0 has infinitely many distinct prime divisors among its counts (not necessarily infinitely many prime counts). If there were finitely many, all would be odd. Take a common period L of 2 modulo p^(1+v_p(H_1)) over that finite prime list. All H_(1+kL) then have the same valuation at every prime in the list as H_1. They would equal H_1, despite strict growth. This separates exact divisor renewal from actually producing primes.

Finally any *fixed finite bank* of terminal modules alone still has sparse output. Its choices commute on the state, and every f≥2. With B≥1 and a target height X, there are at most floor(log₂ X) attachments, so for a bank of b modules there are O((log X)^b) distinct counts from one fixed prefix (count the multiplicity vectors). Thus terminal return solves reusability and breaks common divisors but cannot by itself fill Chan–Pak's gaps. An all-order proof must mix this register with noncommuting moves or allow a substantially wider input family.
