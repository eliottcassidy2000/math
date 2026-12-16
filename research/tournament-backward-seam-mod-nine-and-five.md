# Backward-seam Hamilton counts mod 9 and mod 5

**PROVED** for the backward-seam carrier, not for general tournaments. Let T have odd order, f(k)=C_T(k) its named path-cover polynomial and W the backward-seam wrapper. The [scalar seam operator](https://github.com/eliottcassidy2000/math/blob/0ca10addef5a89d69d0e5218cadef2be7f7832ac/research/tournament-backward-seam-redei-berge-operator-and-blind-depth.md) gives C_{W^r(T)}=L^r f, with (Lf)(x)=x²f(x)+x(f(x+1)−f(x−1)). The polynomial f is odd and remains odd under L. Write H_r=(L^r f)(1).

## The second ternary digit stabilizes up to sign

For every r≥3,
```
H_r ≡ (−1)^(r−3) · 3(f′(0)+f′(1))  (mod 9).
```
Thus every wrap from the third onward has 3-adic valuation exactly one, or every one has valuation at least two. The seed decides which, and the third-wrap cutoff is sharp: for a transitive seed of order three, f(x)=x³, the first two wrapped counts are 9 and 93, but the third count is 1233 (divisible by nine), as are all subsequent wrapped counts.

To prove it, mod 3 the values of any odd integer polynomial satisfy f(0)=0 and f(2)=−f(1), so Lf vanishes on all residues. As soon as g takes values divisible by three, (Lg)(0)=(Lg)(3)=0 mod 9 and all its values remain divisible by three. In particular g=L²f has this boundary condition. For subsequent steps, the normalized pair (g(1)/3,g(2)/3) over F₃ evolves by the all-ones two-by-two matrix; after one update it is diagonal, and thereafter negates each step. The first component at r=3, without normalization, is (L²f)(1)+(L²f)(2) modulo 9. Direct substitution gives 13f(2)+28f(3)+6f(4)−11f(1), congruent to 4(f(1)+f(2))+f(3). Using f(2)=f(−1+3)≡−f(1)+3f′(1) and f(3)≡3f′(0) yields the formula.

For a transitive seed of odd order m≥3, f(x)=x^m, so the second ternary digit vanishes permanently from the third wrap iff 3 divides m. For the singleton it never vanishes after the second wrap. This refines the mod-3 obstruction but does not amplify it indefinitely.

## A three-step quinary clock

Over F₅, the ordered pair (f(1),f(2)) determines the entire odd value function. Under L it is multiplied by A=[[1,1],[-2,2]], with A³=3I modulo five. If (u,v)=(C_T(1),C_T(2)) mod 5, then 5 divides H_r precisely under the corresponding row:

| r mod 3 | Test |
|---:|---|
| 0 | u=0 |
| 1 | u+v=0 |
| 2 | 4u+3v=0 |

Unless both data vanish, either exactly one of the three classes occurs or none does. The full nonzero pair has period twelve because multiplication by three has order four and the first two powers of A have no eigenvector over F₅. For the singleton seed the fifth divisor appears exactly at wraps r≡2 mod 3. The two residue laws give separate tests on the same carrier: the ternary second digit needs derivatives of the seed polynomial, whereas the quinary divisor needs only two seed evaluations. Neither yields a restriction on an unmarked arbitrary tournament.
