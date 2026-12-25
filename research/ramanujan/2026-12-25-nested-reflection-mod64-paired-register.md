# Two more bits of the nested self-converse selector: an adjacent-pair clock

Use the exact path-cover recurrence from [the previous note](https://github.com/eliottcassidy2000/math/commit/16878c89e2decdee92274c7a4c5ebc2bca6dfd0a), also independently obtained by Hadamard. Index pairs from inside out j=1,...,m, and let ε_j be its reverse flag. The innermost flag is immaterial. Starting P_1(r)=r²,
```
P_j(r)=r²P_(j-1)(r)+ε_j r[P_(j-1)(r+1)-P_(j-1)(r-1)].
```
Every polynomial is even with zero constant coefficient. Its reduction modulo4 is r^(2j), since r[(r+1)^(2h)-(r-1)^(2h)] has every coefficient divisible by4 (every odd-index binomial coefficient of an even number is even).

We proved P_j(2)≡0 mod16 for j≥2. More precisely P_2(2)=16(1+ε_2). For j≥3 its first term 4P_(j-1)(2) vanishes mod64. Write P_(j-1)=Σ c_h r^(2h). Since 9^h−1≡8h mod32,
```
P_j(2) ≡ 2 ε_j Σ c_h(9^h−1)
       ≡ 16 ε_j Σ h c_h
       ≡ 16 ε_j(j−1) (mod64).
```
The last step uses coefficientwise reduction mod4.

Since H_j=P_j(1)=H_(j-1)+ε_j P_(j-1)(2), for m≥3:
```
H_m ≡ 1 + 4ε_2
      + 16[ ε_3(1+ε_2) + Σ_(j=4)^m (j−2)ε_j ε_(j-1) ] (mod64).
```
The upper two bits of H modulo64 form a named adjacent-pair register, weighted periodically by j−2 mod4. Modulo32 it reduces to disjoint paired flags ε_4 ε_5, ε_6 ε_7,... and initial ε_3(1+ε_2). The lower visible flag is ε_2. This is quadratic, in contrast to the linear binary grid-fixed tiling count.

Example: at four pairs ε_2=0, ε_3=ε_4=1 gives H=241, so H−1=240≡48 mod64, exactly 16(1+2). With ε_4=0, H=17. The following replay checks the image and attainment:
```python
for m in range(3,8):
    vals=set()
    for b in range(2**(m-1)):
        e=lambda j:(b>>(j-2))&1
        h=1+4*e(2)+16*e(3)*(1+e(2))
        h+=16*sum((j-2)*e(j)*e(j-1) for j in range(4,m+1))
        vals.add(h%64)
    print(m,sorted(vals))
```
At m=7 all eight allowed residues 1,5,17,21,33,37,49,53 occur. At m=6 only 21 is missing. At every m≥7 all eight occur by setting extra flags zero, preserving H. The mod16 fence is therefore the exact modular image at modulus64, still not a universal integer selector.

Compare the archive's [paired-port run expansion](https://github.com/eliottcassidy2000/math/commit/c77241c9dbcd16e8188f96889ed688aef4fb4857) and [marked spectral ambiguity](https://github.com/eliottcassidy2000/math/commit/148e61412eb030a63f4add01d906b5677d08a657): the physical named pair gives a finer register than the linear fixed-path number. Here the parity products arise directly from the coefficient recurrence, not from fitting a Boolean stencil. The modulus64 is a real residue bound; it is not yet a demonstrated relation to the 64 five-tournament tilings.
