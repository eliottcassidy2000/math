"""Recover a board by eliminating its static ghosts, using actual line scans."""
from itertools import product
from random import Random

from pentad_automata import inverse_mod, multiply, remainder
from rule90_clock import rotate, strobe


def generator(q):
    x, y = 2, 1 << q
    return multiply(multiply(1 ^ x, 1 ^ y), multiply(x ^ y, 1 ^ (y << 1)))


def scan_system(q):
    # Select independent actual lines, then choose a fixed right inverse.
    masks = {}
    for row, col in product(range(q), repeat=2):
        for tag in enumerate((row, col, row-col, row+col)):
            masks[tag] = masks.get(tag, 0) | (1 << (q*row+col))
    lines, basis = [], {}
    for mask in masks.values():
        reduced = mask
        while reduced:
            pivot = reduced.bit_length()-1
            if pivot not in basis:
                basis[pivot] = reduced
                lines.append(mask)
                break
            reduced ^= basis[pivot]
    assert len(lines) == 6*q-9

    def scan(board):
        return sum(((board & mask).bit_count() % 2) << i for i, mask in enumerate(lines))

    columns = {}
    for cell in range(q*q):
        word = 1 << cell
        syndrome = scan(word)
        while syndrome:
            pivot = syndrome.bit_length()-1
            if pivot not in columns:
                columns[pivot] = syndrome, word
                break
            old, lift = columns[pivot]
            syndrome ^= old
            word ^= lift

    def lift(syndrome):
        word = 0
        while syndrome:
            old, partial = columns[syndrome.bit_length()-1]
            syndrome ^= old
            word ^= partial
        return word | ((word.bit_count() % 2) << (q*q))

    return scan, lift


def translate_basis(coefficients):
    # f(u) -> f(u+1) in any binary coefficient field; includes every submask.
    result = [0] * len(coefficients)
    for degree, coefficient in enumerate(coefficients):
        submask = degree
        while True:
            result[submask] ^= coefficient
            if submask == 0:
                break
            submask = (submask-1) & degree
    return result


def recover(scans, lift, q, field):
    # Field modulus irreducible of degree >= q, so every quotient row fits.
    frames = list(map(lift, scans))
    n = q*q+1
    J = (1 << n)-1
    inv_ghost = inverse_mod(generator(q), J)
    precision = q-2                # u=x+1, u^precision=0
    inv_y = inverse_mod(2, field)
    inv_A = inverse_mod(2 ^ inv_y, field)

    def fm(a, b):
        return remainder(multiply(a, b), field)

    coefficients = [0]*precision
    for j in range(len(frames)-2, -1, -1):
        old, new = frames[j:j+2]
        defect = rotate(old, q, n) ^ rotate(old, -q, n) ^ rotate(new, 1, n) ^ rotate(new, -1, n)
        # E_j has exponents in [-1,q-3]^2. Lifting xy E_j needs no alias repair.
        shifted = remainder(multiply(defect, inv_ghost) << (q+1), J)
        as_x = [0]*q
        while shifted:
            bit = shifted & -shifted
            row, col = divmod(bit.bit_length()-1, q)
            assert row <= q-2 and col <= q-2
            as_x[col] ^= 1 << row
            shifted ^= bit
        as_u = translate_basis(as_x)[:precision]
        # E_j=(xy E_j)/(xy), and B=u^2/(1+u).
        # The common denominator 1+u amounts to cumulative XOR.
        cumulative = 0
        next_coefficients = []
        for k, term in enumerate(as_u):
            cumulative ^= fm(term, inv_y)
            if k >= 2:
                cumulative ^= coefficients[k-2]
            next_coefficients.append(fm(cumulative, inv_A))
        coefficients = next_coefficients

    quotient = 0
    for col, column in enumerate(translate_basis(coefficients)):
        assert col <= q-4 or not column
        assert column.bit_length() <= q-3
        for row in range(column.bit_length()):
            if (column >> row) & 1:
                quotient ^= 1 << (row*q+col)
    return frames[0] ^ multiply(generator(q), quotient)


def special_orbits():
    q = 8
    scan, _ = scan_system(q)
    x, y = 2, 1 << q
    c = x*x*y*y
    p = (1 ^ x**4)*y*y
    v = multiply(1 ^ x ^ x*x ^ x**3, 1 ^ (x*y**4))
    s = multiply(x*(1 ^ x), 1 ^ (x*y**4))

    for name, quotient, expected in (
            ('p', p, (0, 1, 2)), ('c', c, (0, 2, 7)),
            ('v', v, (0, 2, 4)), ('s', s, (0, 3))):
        board = multiply(generator(q), quotient)
        hidden = []
        for t in range(9):
            if not scan(board):
                hidden.append(t)
            board = strobe(board, q)
        assert hidden == list(expected)
        print(f'{name}: ghost times {hidden}')


if __name__ == '__main__':
    rng = Random(39)
    special_orbits()
    for q, field in ((4, 0x13), (8, 0x11b), (16, 0x1100b)):
        scan, lift = scan_system(q)
        # A linear recovery rule is certified globally by a basis test.
        words = [1 << bit for bit in range(q*q)] + [rng.getrandbits(q*q) for _ in range(10)]
        for word in words:
            initial = word | ((word.bit_count() % 2) << (q*q))
            board = initial
            measurements = []
            for t in range(q//2):
                measurements.append(scan(board))
                board = strobe(board, q)
            assert recover(measurements, lift, q, field) == initial
        print(f'q={q}: {6*q-9} physical line scans per frame, recovered the entire basis')
