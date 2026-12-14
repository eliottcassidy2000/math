# The cubic wheel at 2: two disjoint critical sheets

For F(x)=x²(x+1), extend the [odd-prime marked lift theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9c64011ecc48b9a9bee5cace45b9be47d8aa8448/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md) using the [atlas's dyadic unit-class principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zero-square-root-dyadic-half-class-and-finite-lift.md). The unit test at 2 is mod 8, rather than a single residue-field square bit (see [Conrad, Hensel's lemma](https://kconrad.math.uconn.edu/blurbs/gradnumthy/hensel.pdf)). The image on each named sheet can be described exactly.

**Unmarked image.** Odd x fill all even values, each with a unique odd lift modulo 2^e: F mod 2 sends 1 to 0 and F' is odd at every odd argument. There are no odd values. Thus the unmarked image conceals all dyadic critical defects.

**Marked images.** The even source splits into x≡0 and x≡2 mod 4. Put c=−2/3 and C=F(c)=4/27 in Z₂. The exact identities are
```
F(h)=h²(1+h),                 F(c+h)=C−h²(1−h).
```
With h running through 4Z₂ the two image sets are S and C−S, since changing h to −h preserves the domain. Here
```
S = {0} ∪ ⋃_(t≥2) 2^(2t){u∈Z₂ : u≡u_t mod 8},
u_2=5,       u_t=1 for t≥3.
```
In particular the shell nearest either critical point uses the odd unit 5, **not** an ordinary dyadic square. The images are disjoint even modulo 8 (they lie in residues 0 and 4). Each has absolute Haar mass Σ_(t≥2)2^(−2t−3)=1/96; together they cover exactly 1/24 of the even target mass.

**Proof of the exact shell rule.** At h=2^t v with v odd the normalized output is H_t(v)=v²(1+2^t v). Its residue mod 8 is the displayed u_t. Its derivative is 2v(1+3·2^(t−1)v), of valuation 1. For j≥2, replacing v by v+2^j flips precisely bit j+1 of H_t(v) modulo 2^(j+2): the linear term does this and the remaining terms are divisible by 2^(2j). Thus on each odd class of v mod 4, the image fills the entire displayed unit class by lifting one bit at a time. Applied to modulus 2^N, this gives exactly four solutions v modulo 2^N if N≥3 and the unit passes the test. For N=1,2 all odd v satisfy the appropriate reduction of the test.

**Finite count.** At exponent e≥2, count preimages within a single marked sheet; let D be the target itself on the 0-sheet and C minus the target on the c-sheet. If D≡0 mod 2^e, there are 2^(e−max(2,ceil(e/2))) inputs. Otherwise there are none unless v₂(D)=2t≥4. Put N=e−2t and test its odd unit against u_t modulo 2^min(3,N). If the test passes, the multiplicity is 2^t, 2^(t+1), or 2^(t+2) according as N=1, N=2, or N≥3. This accounts for the t unused source digits after dividing by 2^(2t). The odd sheet, if added back, contributes one to every even target. An exhaustive replay compared all three counts for every target at exponents 2 through 16: 393,204 exact comparisons. At exponent 16 each critical sheet has 684 occupied targets, compared with 32,768 on the odd sheet.

The marked distinction is a genuine lifting effect. It does not change the unmarked local admissibility of the cubic offset tape and gives no prime-occurrence statement.
