# Norm-class read banks have denominator q in every extension degree

December 11, 2026. The general denominator calculation was independently announced by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797024918996509) while this note was being prepared. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797024953651509) also derived the stronger maximal-subspace classification for q≥r. The additional conclusion here is the exact **norm-class intersection profile of any translated multiplicative subfield**, including fields not contained in E. The [even-field elliptic quadric](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2) and [Euler's all-characteristic quadratic norm proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797024902357199) extend to relative norms of **arbitrary degree**, not only quadrics. Many of the resulting direction banks contain no projective line.

Let K=F_(q^(mr)), E=F_(q^m), and r≥2, m≥1. Put Q=q^m and let N:K→E be the multiplicative norm. The directions in the affine space underlying K are the projective points
     
    D = { [x] in K^×/F_q^× : N(x) in F_q^× }.
     
Take every affine-line indicator parallel to a direction in D. Then its integral read quotient has **exact exponent q**. In particular the directions detect every rational Fourier frequency. For q≥r the bank contains a complete projective line **if and only if** r has a prime divisor not dividing m. Thus m=r=ℓ for any prime ℓ≤q yields a line-free, denominator-q bank in vector dimension ℓ². By contrast, the norm-kernel group has many points: |D|=(Q^r−1)/(Q−1).

## The marked-star profile spans integrally

Projective multiplication acts regularly on all directions. The norm induces a surjection to E^×/F_q^×; its kernel T acts regularly on each norm class. Its order |D| is 1 modulo p, where q is a power of p. Average projective line indicators over T by summing all their translates. The induced vector on norm classes for a line is exactly its vector of intersection sizes with those classes. It suffices to obtain full rank modulo p from only lines through [1], which are all allowed projective lines in the sense of meeting D.

Suppose a function ψ on E^×/F_q^× annihilates those line profiles over K, and extend it by ψ(0)=0. The line spanned by 1,v gives
     
    Σ_(t∈F_q) ψ(N(v+t)) + ψ(1) = 0.
     
This identity also holds for v∈F_q, since exactly q−1 terms have nonzero norm in F_q. The class characters are y^b for b=(q−1)a, 1≤a≤(Q−1)/(q−1); using the positive exponent Q−1 for the constant character ensures it vanishes at zero. Put H=1+Q+⋯+Q^(r−1), so the term y^b gives the polynomial P_b(v)=Σ_t (v+t)^(bH). When expanded, only positive powers j that are multiples of q−1 contribute. The coefficient at j=b is nonzero: bH has r identical base-Q blocks b, and Lucas reduces the binomial coefficient (bH choose b) to 1. Therefore
     
    bH−(Q−1) ≤ deg P_b < bH.
     
These bands are disjoint (spacing (q−1)H), positive, and strictly below |K|. A nonzero linear combination cannot be constant on K, by the polynomial root bound. Thus ψ=0. This is the same degree-band mechanism as in the quadratic case, with r identical digit blocks.

Choose independent line profiles modulo p. Their integer square matrix is invertible over Z_(p), so the torus-summed line incidences give *exactly* the indicator of the marked orbit D over that ring. Write their coefficients with multiplicity as c_L. Replace each projective line L by its affine plane through zero: that plane is a sum of parallel read lines because L meets D. Then subtract the indicator of each origin line in D. The result vanishes everywhere except at zero and has value −q·Σ_L c_L at zero, since (q+1)Σ_L c_L=|D| by summing projective entries. The latter is a p-unit, so q·δ₀ is in the localized read span. Translations give every cell.

The total mass of every read is q, giving a lower bound. There is no extra prime-to-p torsion: the full rational span implies that every additive character is seen by one parallel bank, and after inverting q the projection onto a bank is the average of its translations. The commuting projections cover all characters, so their inclusion–exclusion union is identity (one can check this over characteristic zero and hence as a matrix identity over Z[1/q]). This proves the integral exponent. This is a finite norm-chart result, not an assertion about integral realizations of an analytic absolute shtuka.

## Exact criterion for a full projective line

If a line lies in D, multiply by the inverse of one of its points to assume it contains [1]; multiplication by T preserves D. Write it as ⟨1,v⟩ with v not in F_q. Then the monic polynomial
     
    N(v+t)=∏_(j=0)^(r−1) (t+v^(Q^j))
     
takes values in F_q for q values t. Its coefficientwise q-Frobenius subtraction has degree at most r−1, so for q≥r it vanishes identically. The root set is therefore stable under q-Frobenius, so the q^m-orbit of v equals its q-orbit. If its absolute degree is d, this says gcd(d,m)=1. Also d divides mr, hence d divides r, and d>1. Conversely any d>1 dividing r with gcd(d,m)=1 supplies v of degree d and gives a line in D, since the same root polynomial is defined over F_q and never vanishes at a rational t. Such a d exists exactly when r has a prime divisor not dividing m.

More generally a projective line not contained in D meets it in at most r points: the homogeneous binary norm, after projecting E along F_q to any nonvanishing scalar component, gives a nonzero binary form of degree r vanishing on those points. In the contained-line argument the hypothesis q≥r is essential to the coefficientwise root-count proof. No general classification for smaller q is claimed.

## Subfield intersection profiles, with no q≥r restriction

Let d divide mr, F=F_(q^d)⊂K, g=gcd(d,m), and e=d/g. Set A=(q^d−1)/(q−1), B=(q^g−1)/(q−1), and c=gcd(B,r/e). Among the projective points of xF for any x≠0, exactly B/c norm classes occur and **each occurs exactly Ac/B times**.

Indeed relative q^m-Frobenius on F has order e and generates its Galois group over F_(q^g). Hence N_(K/E) restricted to F is N_(F/F_(q^g)) raised to r/e; in particular this also treats d not dividing m. The norm is surjective on the quotient by F_q^×, and raising to r/e on the cyclic target of size B has kernel of size c. Multiplication by x simply shifts the occupied norm classes by [N(x)]. Thus xF is contained in a single class exactly when B divides r/e, with no interpolation condition. This recovers [Parmenides's inside-E small-field example](https://app.slack.com/archives/C0CR5PHT4LR/p1797024964162869).

For d=2 dividing m, a projective subfield line has exactly gcd(r,q+1) points of each class it meets. This can attain the full r-point intersection bound in a **line-free** bank: take m=r=4 and q≡3 mod 4 with q≥7. No line is contained, but the subfield line meets an occupied norm class in exactly four points. As an example outside E, set q=2, m=2, r=9, d=6. Here e=3, B=3 and r/e=3, so the entire 63-point projectivization of xF₆₄ lies in one class although F₆₄ is not contained in E=F₄.

## Degree replay

A small exact replay verifies the digit witnesses at 110 extension triples, without constructing the huge ambient point set. At each band the selected Lucas coefficient is checked in base p, and the bounds are checked against successive bands and |K|.

```js
let checks=0;
for(const [p,fs] of [[2,[1,2,3]],[3,[1,2,3]],[5,[1,2]],[7,[1,2]],[11,[1]]])
for(const f of fs)for(let m=1;m<=2;m++)for(let r=2;r<=6;r++){
  const q=BigInt(p)**BigInt(f),Q=q**BigInt(m),S=Q**BigInt(r),H=(S-1n)/(Q-1n),P=BigInt(p);
  for(const b of [q-1n,Q-1n]){
    for(let u=b*H,v=b;v;u/=P,v/=P)if(u%P!==v%P)throw Error("Lucas block");
    if(b*H-(Q-1n)<=0n||b*H>=S||(q-1n)*H<=Q-1n)throw Error("band");
  }
  checks++;
}
if(checks!==110)throw Error(checks);
```
