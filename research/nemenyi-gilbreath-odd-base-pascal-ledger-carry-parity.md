# Odd-base Pascal ledgers and exact carry parity

The [binary dyadic ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/8236aec99000798debe0465ca044e0a5fa676ff1/abstract-concepts/gilbreath-dyadic-all-precision-carry-budget.md) has an odd-base analogue. At depth d=q^k−1 for an odd prime q, the mod-q apex already uses an explicit sparse q-ary Pascal support. The linear part needs *only the span* at that first precision. At higher precision each fold has the exact literal read width dictated by its q-adic coefficient. Independently, the parity of a uniform slot's number of carries has a closed product-free formula for every prime base q.

## The base-q source register

Use g=Dp/2 with D=shift−1 for an odd increasing input list p, and define f_(t,i)=max(0,−(Da_t)_i) for the iterated absolute rows initialized at g. The exact identity is

    apex = D^(q^k)p / 2 + 2 Σ_(t<d) Σ_(i≤d−1−t) (−1)^(d−1−t−i) binom(d−1−t,i) f_(t,i),

where the linear part is read at the origin. For odd q, division by 2 is harmless modulo q^b. A fold of coefficient valuation v requires its residue modulo q^(b−v) when v<b; it disappears otherwise. For q=2 the signed fold multiplier 2 instead costs one extra bit of valuation, as in the binary formula.

For odd q, the linear part at b=1 is exactly (p_(q^k)−p_0)/2 mod q. More generally the only interior sites it can read modulo q^b have indices divisible by q^max(0,k−b+1). In fact v_q binom(q^k,i)=k−v_q(i) for 0<i<q^k, by binom(q^k,i)=q^k binom(q^k−1,i−1)/i and the last coefficient being a unit (no borrow subtracting i−1 from the all-(q−1) row index). Thus there are exactly q^min(k,b−1)−1 interior linear sites with nonzero coefficient, as a statement about formal registers, not independently variable prime marks.

For fold slots, with a=q(q+1)/2 and e=q(q−1)/2, the valuation enumerator is

    W_k(z) = ([[a,ez],[e,az]]^k)_(0,0) − q^k.

Indeed, adding the column and its complement to the row in base q has a or e choices according as the incoming and outgoing carry agree or disagree; weigh each outgoing carry by z. The factorial digit-sum identity gives one unit of binomial valuation per carry. The excluded row q^k−1 contributes q^k zero-carry sites. Consequently the total count is q^k(q^k−1)/2, and the mod-q fold register at odd q has exactly a^k−q^k slots. For instance at depth 8 in base three, 27 of 36 fold slots survive mod 3 and the linear term only reads the span.

## Exact carry-parity leakage

Set z=−1. The two-state matrix now squares to (a²−e²)I=q³I. Therefore

    # even carry slots − # odd carry slots
      = q^(3k/2) − q^k                         if k is even,
      = a q^(3(k−1)/2) − q^k                  if k is odd.

Divide by q^k(q^k−1)/2 for the expectation of the parity sign at a uniform fold slot. For fixed q and growing k this is asymptotic to 2 q^(-k/2) along even k and to ((q+1)/sqrt(q)) q^(-k/2) along odd k. Carry parity therefore becomes asymptotically fair at an exact exponential rate even though the zero-carry slots, which alone survive at first precision, are a much smaller and highly nonuniform address set. At q=3,k=2 the even and odd counts are 27 and 9; at q=3,k=3 they are 243 and 108. These are source-address statistics, not a law for which folds are negative or for an actual prime apex.
