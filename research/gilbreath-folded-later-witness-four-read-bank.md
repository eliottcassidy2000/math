# One shared later setting at the penultimate reference

The [reusable later-witness theorem](https://github.com/eliottcassidy2000/math/blob/df22fb406d80215bc29c9d0b0544a45bd39a33d5/research/gilbreath-fourth-bit-sharp-reusable-later-witnesses.md) needs two distinct individual later gates at the penultimate reference. For every dyadic P≥16, they can be switched together in **one fixed later setting** with full interior rank. Thus only four evaluations are needed per earlier experiment, not separate four-read interactions with each later gate. This does not reduce the number of physical gates in that setting.

Use h₁=(P−5,1) and h₃=(P−5,3); both are active and invisible mod four. In a four-read mixed difference, either apply both later edits or neither. Any path goes through at most one of them, since their heights agree. Thus the normalized mask produced by earlier gate (u,i) is its own mask precisely when it reaches exactly one witness mod two. Equivalently exactly one of i−1,i−3 is a nonnegative submask of K=P−5−u.

Write Y=1+z. Multiply all earlier polynomials by Y^4/z, giving transformed rows z^(i−1)Y^(u+4). Here are pivots of every degree n=5 through P+1:
- For odd n≤P−3 take (u,i)=(n−4,1). The first shift is zero and the second negative.
- At n=P−1 use (2,P−6). The first shift equals K=P−7, the second has bit 1 set and K does not. At n=P+1 use (P−7,5); K=2 allows only shift 2.
- For n divisible by 4 use (n−6,3). K≡1 mod 4 allows shift zero but not 2.
- For n≡2 mod 4 write n−2=N+j with N its highest power of two. If j>0, use (N−2,j+1). Now j is divisible by 4 and is a submask of the low bits N−3 of K=P−N−3. The shift j−2 has bit 1 set and fails. Invisibility holds because j has a nonzero bit above bit 1 and below N.
- If j=0, use the sum of (N−2,2) and (N−1,1). The first has shifts 1 and −1 with K odd, the second has shifts 0 and −2. Their transformed sum is zY^(N+2)+Y^(N+3)=Y^(N+2), of the needed degree.

All displayed gates also satisfy i&u≠0 and their triangle bounds. These P−3 degrees prove full rank, which is maximal because the original masks are even and omit both outer sources. The same fixed setting at width 8 has rank 4 rather than 5: the earlier gates at widths below its later height 3 give only the two-source union from heights 1 and 2 (a direct Lucas check). No claim is made about alternative joint settings at width 8, or about changing actual prime-gap signs.
