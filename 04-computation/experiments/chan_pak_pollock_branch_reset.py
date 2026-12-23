"""Verify the signed branch reset, including the corrected side counts."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product


def check(flag):
    if not flag:
        raise ArithmeticError("signed reset check failed")


def bits(n):
    return bin(n)[2:]


def bar(word):
    return word[::-1].translate(str.maketrans("01", "10"))


def one_apex(word):
    p, h = 0, 1
    for d in word:
        if d == '0':
            h += p + (p & 1)
        p = 2*p + int(d)
    return h


def singleton(d):
    return 1, 0, int(d)


def triangle(s):
    # Lexicographic edges of 0->1->2->0 have only the 02 edge reversed.
    return 3, 2, (1 << int(s, 2))-1


def paths(blocks):
    # Split a path at the apex. Each side uses the blocks in order.
    states = Counter({(True, False): 1})
    for size, mask, wins in blocks:
        edges = {(v, u) if (mask >> i) & 1 else (u, v)
                 for i, (u, v) in enumerate(combinations(range(size), 2))}
        nxt = Counter()
        for order in permutations(range(size)):
            for cut in range(size+1):
                left, right = order[:cut], order[cut:]
                if not all((x, y) in edges for side in (left, right)
                           for x, y in zip(side, side[1:])):
                    continue
                for (enter, started), weight in states.items():
                    if right and not started and not wins & (1 << right[0]):
                        continue
                    last = not (wins & (1 << left[-1])) if left else enter
                    nxt[last, started or bool(right)] += weight
        states = nxt
    return states[True, False]+states[True, True]


def singles(word):
    return list(map(singleton, word))


def chart(r, plus, middle):
    p, q = 3*r+2*plus, 5*r+1+2*plus
    left, right, g = ("0101", "1001", "0") if plus else ("1010", "0110", "1")
    a, b = bits(p)+left+g, bits(q)+right+bar(g)
    word = a+middle+bar(b)
    c = 135*r+98-3*(r % 2) if plus else -135*r-40+3*(r % 2)
    h = one_apex(word)
    check(h == paths(singles(word)) == one_apex(bar(word)))
    if middle:
        x, y = int(a, 2), int(b, 2)
        reading = (one_apex(a)+one_apex(b)+one_apex(middle)-2
                   + x*y*2**len(middle)+x*int(bar(middle), 2)+y*int(middle, 2)
                   + (x % 2)*(middle[0] == '0')+(y % 2)*(middle[-1] == '1'))
        check(h == reading)
    for shift, x, u in [(0, word, p), (2, bar(word), q)]:
        n = u.bit_length()
        blocks = singles(x[:n])+[triangle(x[n:n+2]), triangle(x[n+2:n+4])]
        check(paths(blocks+singles(x[n+4:])) == 9*h+c+shift)
    return h, c


def core(a, b, mask=None, wins=None):
    front, back = bits(a), bar(bits(b))
    mid = [] if mask is None else [(4, mask, wins)]
    h = paths(singles(front)+mid+singles(back))
    if not mid:
        check(h == one_apex(front+back))
    return h


# First two choices, three middle words, corrected seed, three upper counts.
# Products are ordinal sums. A directed triangle has three directed paths.
def certificates():
    yield (0, 0), (8982268, 2501342, 7559771), (
        core(3, 3)*core(200318, 358047), core(2616037, 2714263),
        core(46, 48)*core(120717, 232083), core(18133441, 31717624))
    yield (0, 2), (13779209, 8086681, 14821884), (
        core(661712, 1192923), core(838927, 264636, 59, 4),
        core(7310651, 8746027), core(4045308, 4445368, 59, 2))
    yield (2, 0), (8910642, 1218705, 1204515), (
        core(697074, 1131567), core(2073158, 3424281),
        core(5911045, 10808867), core(20369480, 28229749))
    yield (2, 2), (16470639, 5895283, 6983037), (
        core(845223, 933449), core(2080143, 3413590),
        core(6033592, 10591834), core(5, 6)*core(2802816, 231090, 61, 6))


def pollock(a):
    return 45*a*(3*a+1)//2-1


def pollock_outputs():
    # For each seed list the lower and upper solutions at each of three steps.
    return {
        (0, 0): (
            (core(2578627, 2753640), core(2384983, 2977217)),
            (core(5718391, 11175437), core(7702428, 8296801)),
            (3*core(11101296, 17269744), core(18058357, 31849502))),
        (0, 2): (
            (core(1908772, 3721947), core(2071830, 3429020)),
            (core(6849313, 9335118), core(6991038, 9145873)),
            (core(21756300, 26449918), core(7944455, 3018102, 58, 8))),
        (2, 0): (
            (3*core(1445958, 1636533), core(784494, 282788, 59, 8)),
            (core(1562181, 1278094, 59, 4), core(7743729, 8250766)),
            (3*core(10759856, 17813909), core(19567088, 29387372))),
        (2, 2): (
            (core(1244995, 178232, 59, 9), core(2257698, 3145130)),
            (core(7923597, 8065379), core(6773076, 9435419)),
            (core(3, 5)*core(5360194, 5647490), core(18287396, 31451242)))
    }


def run():
    for plus, r, w in product((False, True), range(1, 6), ('', '01', '10')):
        chart(r, plus, w)
    check(paths([(3, 2, 0)]) == 3)
    # Flipping just the left guard in the negative chart raises c by six.
    u = bits(3)+'1010'+'01'+bar(bits(6)+'0110')
    v = singles(bits(3))+[triangle("10"), triangle("10")]+singles(u[6:])
    check(paths(v)-9*one_apex(u) == -135-37+6)
    check(Fraction(9, 160) > Fraction(1, 36))
    check(Fraction(9, 160) < Fraction(2, 9))
    outputs = pollock_outputs()
    digits = set()
    for choice, words, cert in certificates():
        x = cert[0]
        correction, a = pollock(3), 3
        y = x
        for k, w in enumerate(words):
            h, c = chart(a//2, k % 2 == 0, f'{w:024b}')
            check(h-correction == x and h-pollock(a) == y)
            low, high = outputs[choice][k]
            check(low == 9*h+c-pollock(3*a+1) and high == low+2)
            check(low == 9*y-(678, 3510, 6348)[k])
            check(cert[k+1] == 9*x+2)
            correction = 9*correction+c
            a = 3*a+1
            if k < 2:
                x = 9*x+choice[k]
                y = low+choice[k]
        check(correction == 505688 and a == 94)
        for d in (0, 2):
            digits.add((9*x+d) % 729)
        print(choice, cert[0], x, 9*x, 9*x+2)
    check(digits == {81*a+9*b+c for a, b, c in product((0, 2), repeat=3)})
    print("Terminal corrected residues modulo 729", sorted(digits))


if __name__ == '__main__':
    run()
