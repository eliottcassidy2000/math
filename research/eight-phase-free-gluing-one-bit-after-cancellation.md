# Minimum exact syndrome read for free eight-phase gluing

Let an even number N≥4 of independently chosen odd labels p_i modulo eight specify the [quadratic form gluing problem](https://github.com/eliottcassidy2000/math/blob/3d4b00da4e350f9bf495d792ea3fa64be08eba39/research/bott-eight-free-gluing-and-binary-shadow-classification.md). Write p_i=1+2x_i+4y_i for x_i,y_i binary. Then the two linked obstructions have a small nonlinear syndrome:
```
X0 = XOR x_i,
X1 = XOR_(i<j) x_i x_j,
Y  = XOR y_i.
```
Indeed if w=sum x_i then (X0,X1) is w mod4: the second bit is binom(w,2) mod2. The phase exponent is N+2w+4Y mod8, whereas the binary-shadow phase exponent is N−2w mod8. Both phase readings are recovered from these three bits and jointly determine them. All eight happen at fixed N≥4.

The free-gluing condition simplifies to
```
w = N/2 mod 4,   Y=N/2 mod 2.
```
This follows from the binary-shadow condition N−2w=0 mod8 and substitution into the overall phase. For example (1,1,1,5) has N=4, w=0, Y=1: the overall phase cancels but the required mod-four weight is wrong. The quadratic pair term is the same Boolean carry seen when comparing XOR with integer count, rather than an additional sign attached to an unlabeled product.

On the promise that the overall phase cancels, **one affine bit suffices** to decide whether gluing is free: take the parity Y of the high bits. The phase equation already determines both bits of w mod4 from Y, and the only possible w classes differ by two; the free condition selects Y=N/2 mod2. Both outcomes occur for even N≥4, so zero additional bits cannot work. Without that promise, however, the exact joint syndrome has algebraic degree two and cannot be replaced by affine bits with affine decoding, because X1 is explicitly quadratic. The two tests should not be charged twice when the first is certified.

## Even without the promise: exactly N+1 affine bits

Suppose the read bank itself must be affine over F₂, but its decoder is arbitrary, and it must reconstruct the two phase exponents for all labels. Then exactly N+1 bits are necessary and sufficient. Any translation (u,v) in the kernel of the affine read must preserve w mod4 and Y everywhere, since the two output phases recover those values. The change in w upon shifting x by u is wt(u)−2·|supp(x)∩supp(u)|. If u is nonzero this varies by 2 modulo 4 when a single x at a position of supp(u) is toggled; it cannot vanish for all x. Thus the kernel lies in u=0, Y(v)=0, of dimension N−1, so rank at least 2N−(N−1)=N+1 is necessary. Reading all x_i and just Y attains it. In contrast, the three-bit quadratic syndrome is information-theoretically optimal with no restriction to affine reads.
