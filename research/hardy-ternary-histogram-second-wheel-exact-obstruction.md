# Three digit colors: exact second-wheel mixing or obstruction

Extends the [two-color second-wheel calculation](https://github.com/eliottcassidy2000/math/blob/560759312b4397c122b02f5d825bc3ccd60faa5c/research/hardy-digit-histogram-exact-second-wheel.md). Let b≡1 mod 3; fix the digit histogram in an upper word of length 3R, allowing leading zero there, and optionally fix a lower suffix. For permutations of the upper word, let a,b1,c count the digits in classes 0,1,2 mod 3. The upper word has a fixed residue mod b−1, and exactly three residues above it mod 3(b−1). **The three counts are equal iff a,b1,c are not all congruent modulo 3.** The suffix only translates/permutates the three classes. When they are all congruent, the imbalance is never zero, even with all three colors present.

Proof: b^i≡1+i(b−1) mod 3(b−1). Thus the three lifts are indexed, up to translation, by Σi d_i mod 3. Uniform permutations of the marked histogram induce uniform permutations of its three residue colors (each color word has the same number of finer lifts). Write ω for a primitive cube root. The unnormalized first Fourier coefficient of the color word counts is
[x^a y^b1 z^c] ((x+y+z)(x+ωy+ω²z)(x+ω²y+ωz))^R
= [x^a y^b1 z^c](x³+y³+z³−3xyz)^R.
This coefficient is real, hence the two nontrivial Fourier coefficients agree and the counts are of shape (u,v,v) in the Σi d_i coordinates, with u−v equal to the displayed coefficient. If a,b1,c are not congruent no monomial gives the coefficient. Otherwise let j0=0,1,2 be their common least residue and let A=(a−j0)/3, B=(b1−j0)/3, C=(c−j0)/3. The j0 term is
T0 = (−3)^j0 R!/(A!B!C!j0!).
All subsequent terms have j=j0+3h for h≥1 and their ratio to T0 is (−3)^(3h) times three integer falling factorials divided by (j0+3h)!/j0!. Legendre's factorial valuation gives v3 of this ratio ≥3h−(j0+3h)/2 >0. Thus v3(u−v)=v3(T0) exactly, with no cancellation. This proves necessity as well as sufficiency. The argument pertains to integer histogram words, not to actual twin starts.

Example: with each color present three times the coefficient is 6−27=−21, so the 1680 color words split as (546,567,567). The base-seven (1,1,3) permutations have residue color counts (1,2,0), hence the three values are equal mod 6 and distinct mod 18.
