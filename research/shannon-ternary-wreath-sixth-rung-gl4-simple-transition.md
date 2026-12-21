# Sixth ordinary ternary wreath rung: the large jump and center reversal

The fifth rung 221184 from [the exact replay](shannon-ternary-wreath-fifth-rung-221184.md) has a 512-element normal binary kernel K. Its class structure gives the next rung without enumerating trillions of elements.

## Identifying K and its quotient action

Use permutations maps in the fifth-rung replay as the 512 elements of K. Compute group conjugacy sizes. There are 16 elements of class size1, 240 of size2, 256 of size16. The first 256 form an elementary abelian subgroup A characteristic by class size. An involution t outside A acts by J=I+N, with N rank4 and N²=0. Therefore K=(C2^4 wr C2) in the sense (C2^4 x C2^4) semidirect C2 swapping the two 4-bit shores. The quotient S=SD16 acts trivially on A, and its two generators a,b both send t to z t, where 0 != z in Z=ker N=im N.

These facts are verified by literal permutation arithmetic from the fifth-rung code: select A by class-size <=2; enumerate a basis by greedily adjoining first unrepresented element using the original order of the maps; take first involution outside A. In this basis the eight column bitmasks for J are [1,3,4,12,21,63,64,192]; the columns for a,b are both [1,2,4,8,16,32,64,128]; both t shifts are bitmask64. These give an exact compact certificate, with basis length8 and 256 distinct sums. An arbitrary basis adapted to N rewrites A as (x,y) in F2^4 x F2^4, J(x,y)=(x+y,y), z=(z0,0).

## Sixth-rung calculation for m binary pairs

For any m >=2 with this marked action, let A=F2^(2m), K=A semidirect <t>, S=SD16 acting as above on K. In K the elements of A have conjugacy class size at most2 whereas elements outside have class size 2^m, so A is characteristic. An automorphism of K restricts to L on A commuting with J and sends t to u t with u in Z. Write
```
L = [[P,Q],[0,P]], P in GL_m(2), Q any m-by-m binary matrix.
```
In an automorphism of B=K semidirect S over the identity of S, the images of a,b must be k_a a and k_b b with each k in A: their action on A must stay trivial. Compatibility on t is exactly
```
N k_a = Lz+z = N k_b.
```
It requires the same y-coordinate (P+I)z0 for each lift; each x-coordinate is freely chosen. The S relations a^8=b^2=1, b a b=a^3 impose no additional constraint because S acts trivially on A and A has exponent2. Thus every P,Q,u and pair of free x-coordinates is admissible. Count:
```
|Aut_S(B)| = |GL_m(2)| * 2^(m^2+3m).
```
For m=4 this is 5,411,658,792,960. The fifth rung is still P_Heis semidirect B with B a 2-group, so the normalizer compiler from the preceding note applies. Its ordinary automorphism group has order
```
432 * 20160 * 2^28 = 2,337,836,598,558,720.
```

## Center reverses from four dimensions to one

For clarity the next kernel has explicit structure. Set R=Q P^-1; write k_a=(r,(P+I)z0), k_b=(s,(P+I)z0), u=(u0,0). Replace r,s by r+Qz0,s+Qz0. Under composition, R transforms by matrix conjugation under P, and the three adjusted vector registers transform naturally by P. So the next kernel is
```
(Mat_m(F2) additive x (F2^m)^3) semidirect GL_m(2).
```
For m=4 its center consists of the two scalar matrices in Mat_m, with all vector registers zero: the center of GL4(2) is trivial, its common fixed vector space is zero, and the matrices commuting with all of GL4(2) are scalar. The nontrivial element corresponds to inner conjugation by t in B (Q=I, P=I, u=0, k_a=k_b=z). As the S action sends t to zt with z central in B, this automorphism is fixed by S. The center of the total sixth group is therefore C2, since the P and S components cannot centralize the faithful action and determinant sign. Thus the apparently doubling center pattern C2 -> C2² -> C2^4 reverses at the sixth step: C2^4 -> C2. The sixth group is not complete either.

The next kernel is no longer a 2-group (GL4(2) is A8), so the Schur-Zassenhaus argument for the next step cannot be repeated without a new structural analysis. This is a precise transition from a dyadic carry regime to a nonabelian finite simple quotient, not a proof of an indefinitely growing tower.

## Replay extension to the fifth certificate

After constructing maps and mul/con/inv in the linked fifth-rung code, use permutation composition to list product M[i][j], inverse and identity by lookup of arrays; for each i compute the set of conjugates. The histogram is {1:16, 2:240, 16:256}. Greedy sum enumeration on the first two classes yields basis size8 and 256 distinct products; all squares identity there. The first outer involution is map index64 (0-based). Conjugate the basis by t for J. Compute S action on maps by conjugating each permutation by the inner section a=16 or b=128 of B4; its matrix on A is identity and its t displacement is coordinate64 in the basis. This verifies all premises of the symbolic sixth-rung count. No direct permutation enumeration on the enormous sixth group is required.
