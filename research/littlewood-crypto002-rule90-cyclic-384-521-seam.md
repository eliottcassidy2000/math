# 002: Rule-90 cyclic size 521 versus 384, exact odd/even structural seam

Scope: [000002-fast-p521-p384](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000002-fast-p521-p384) is an engineering directory. Only the public manifest was examined; the following is independent cellular automaton arithmetic using the two size labels, not implementation analysis or a result about either elliptic curve.

Let Rule 90 act on a periodic binary ring of n sites by T=S+S^-1, S cyclic shift. Identify states with F2[x]/(x^n-1). Write n=2^a m, m odd. Over F2,
x^n-1=(x^m-1)^(2^a), T=x^-1(x+1)².
The factor x+1 occurs with multiplicity 2^a; it is coprime to the rest. By the Chinese remainder theorem, T is nilpotent on that factor, invertible on every other factor. Exactly
rank T^j = n-min(2j,2^a),   stable rank =n-2^a.
The transient nilpotent depth is ceil(2^a/2), and the stable state is zero on the (x+1)-primary component. This is an exact structural cutoff from the period's two-adic valuation, independent of the initial bit pattern.

## Two size marks

At n=384=128*3, rank drops two per iteration until j=64, when stable dimension is 256. The only other factor is x²+x+1, with multiplicity128. On this factor T+1=x^-1(x²+x+1), so T is unipotent with nilpotent part of exact order128. Hence its action on the stable component has exact order128; for j=0,...,7,
#Fix(T^(2^j)) on stable component = 2^(2*2^j).
The number of states of exact period 1 is 4; for period 2^j (j>=1) it is 2^(2*2^j)-2^(2*2^(j-1)), and the number of cycles is that count divided by 2^j. Thus the successive cyclic memory depths are exactly powers of two, including all intermediate periods.

At n=521 odd, stable rank is 520 immediately after one step. Direct modular recurrence computes ord_521(2)=260 (indeed 2^260=1 mod521 with no earlier positive exponent). The nontrivial cyclotomic factor splits into two irreducibles of degree260, accounting for both 260-dimensional carriers. On a root alpha of order521, the element T=alpha+alpha^-1 is fixed by the power 2^130 since 2^130=-1 mod521. Its Frobenius orbit length is exactly130: equality of alpha^(2^j)+alpha^(-2^j) with alpha+alpha^-1 forces alpha^(2^j) to be one of the only two roots alpha,alpha^-1 of z²+(alpha+alpha^-1)z+1=0, hence 2^j=+/-1 modulo521. It follows that both local eigenvalues lie in F_(2^130), and their multiplicative periods divide the ODD integer 2^130-1. We do not claim the exact order inside that odd divisor. There are no positive even cycle lengths on the stable component.

So the same cyclic linear rule, at sizes marked 384 versus521, exhibits slow 64-rung nilpotent erosion and a pure 2-power stable clock versus one-step erosion and purely odd stable clocks. The trace alpha+alpha^-1 shrinks the Frobenius orbit by precisely a factor2; a numerical equality of dimensions alone does not identify those dynamical carriers.

Three archive roots: [moving Rule90/150 rim](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57), [Frobenius subfield tournament conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md), [binomial Frobenius shortest cycle and mark loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md). The source label provides the two integer sizes only, not evidence of any relation between elliptic curve implementations and Rule 90 or Collatz.
