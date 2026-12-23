"""Simultaneous Pollock subtraction, modular control and nine physical edits."""

from chan_pak_prescribed_subtraction_at_fixed_ends import (
    base, bar, bits, check, count, free_space, masks, pollock, witness,
)
from chan_pak_pollock_branch_reset import paths, singleton, triangle


# Indexed by the desired count modulo nine, using zero-based positions.
TAG = '0010100110010110011010110'
EDITS = ((5, 15), (14, 16), (19, 21), (5, 12), (8, 10),
         (10, 12), (3, 15), (4, 6), (1, 3))


def direct(w, i, j):
    blocks = []
    k = 0
    while k < len(w):
        if k in (i, j):
            blocks.append(triangle(w[k:k+2]))
            k += 2
        else:
            blocks.append(singleton(w[k]))
            k += 1
    return paths(blocks)


def corrections(U):
    word = bits(U)
    check(word.endswith(TAG))
    out = []
    for r, (i, j) in enumerate(EDITS):
        if j == i+2:
            p = int(word[:len(word)-len(TAG)+i], 2)
            z = int(TAG[i+4] == '0')
            if TAG[i:i+4] == '0101':
                delta = 45*p+14-3*(p % 2)-6*z
            else:
                check(TAG[i:i+4] == '1001')
                delta = 27*p+16+3*(p % 2)-6*z
        else:
            delta = 0
            for k in (i, j):
                if TAG[k:k+2] == '00':
                    continue
                check(TAG[k:k+2] == '01')
                p = int(word[:len(word)-len(TAG)+k], 2)
                delta += 3*(3*p+2-p % 2-2*int(TAG[k+2] == '0'))
        check(delta % 9 == r)
        out.append(delta)
    return out


def period(q):
    k = 1
    while pow(2, k, q) != 1 % q:
        k += 1
    return k


def grid(a, M):
    # For odd target classes modulo 2M. Low bits first.
    r = (2*M & -(2*M)).bit_length()-1
    q = (2*M) >> r
    F = pollock(a)
    w, z, v, u = masks(a)
    x, y = base(a, F)
    b = len(TAG)
    fixed = (int(TAG, 2)-x)*pow(v, -1, 1 << b) % (1 << b)
    check(fixed % 2 == 0)
    L = max((x+v*fixed).bit_length(), (y+u*fixed).bit_length())+r+2
    d = len(w)
    order = period(q)
    both = []
    for gap in [0]*(q-1)+list(range(1, r)):
        # The upper copy stays put. The lower moves upwards by step.
        step = (1+r//order)*order
        high = L+step+d+gap
        both.append(((1 << high) + (1 << L), (1 << high) + (1 << (L+step))))
        L = high+d+r+2
    m, top = free_space(a, F, L)
    return m, top+fixed+sum(x for x, y in both), [y-x for x, y in both], q, r


def verify(a, M):
    m, t, switches, q, r = grid(a, M)
    F = pollock(a)
    w, z, v, u = masks(a)
    modulus = 2*M
    U, V, G, K = witness(a, F, m, t, m < 400)
    ds = corrections(U)
    s = U.bit_length() - len(TAG)
    for i, (l, h) in enumerate(EDITS):
        for mid, g in ((w, G), (z, K)):
            b = bits(U)+mid+bar(bits(V))
            check(direct(b, s+l, s+h) == 9*g+ds[i])
    parents = {}
    for j in range(q):
        shift = sum(switches[:j])
        for mask in range(1 << (r-1)):
            tt = t+shift+sum(x for i, x in enumerate(switches[q-1:]) if mask >> i & 1)
            P, Q, H, C = witness(a, F, m, tt)
            check((P-U) % modulus == (Q-V) % modulus == 0)
            check((C-K+j) % q == 0)
            actual = corrections(P)
            check(all((x-y) % (9*modulus) == 0 for x, y in zip(actual, ds)))
            check(H-C == F)
            parents[C % modulus] = C
    check(len(parents) == M)
    out = {(9*C+x) % (9*modulus) for C in parents.values() for x in ds}
    check(out == set(range(1, 9*modulus, 2)))
    print(a, M, 'parents', len(parents), 'outputs', len(out), 'width', m)


def verify_blocks(M):
    from chan_pak_pollock_parent_witnesses import GENERIC, word
    from chan_pak_expanded_ternary_carries import triple

    # X=41, Y=37 give U=37, V-1=40 and the 100 / 1010 triple.
    # The constant difference is -6. Four positive pairs take it to +2.
    r = (2*M & -(2*M)).bit_length()-1
    q = (2*M) >> r
    order = period(q)
    step = (1+r//order)*order
    spacer = '0'*(r+2)
    seen = set()
    for j in range(q):
        for mask in range(1 << (r-1)):
            def middle(side):
                up, down = GENERIC[0][side], GENERIC[1][side]

                def cell(g, toggle):
                    left = g if toggle else g+step
                    return up+'0'*left+down+'0'*(g+step-left)+spacer

                odd = ''.join(cell(0, i < j) for i in range(q-1))
                even = ''.join(cell(i+1, mask >> i & 1) for i in range(r-1))
                return '0'+up*4+spacer+odd+even

            src = word(41, middle(0), 37)
            dst = word(37, middle(1), 41)
            h = count(dst)
            check(count(src) == h+2)
            seen.add(h % (2*M))
            if j == mask == 0:
                check(triple(dst, 0) == [3*h-2, 3*h, 3*h+2])
    check(len(seen) == M)
    print("signed blocks", M, "parent classes", len(seen))


if __name__ == '__main__':
    try:
        corrections(int('11'+TAG[:-4]+'0000', 2))
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("damaged tag was accepted")
    for a in (3, 10, 31, 94):
        for M in (1, 3, 4, 7, 12, 16, 27, 40):
            verify(a, M)
    verify(3, 81)
    for M in (3, 4, 12, 20):
        verify_blocks(M)
