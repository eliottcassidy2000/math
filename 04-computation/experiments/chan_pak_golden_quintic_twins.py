"""Quintic profile collision, all small assignments and one large certified prime."""
from itertools import product
from math import comb, gcd
from subprocess import check_output

from chan_pak_exact_multiplicity import constant_checks
from chan_pak_independent_movers import slots
from chan_pak_prescribed_answer import bits, read_code, strong


def readings(out, t):
    """Subset recurrence for P(1),...,P(t), allowing empty slots."""
    size = 1 << len(out)
    paths = [1] * size
    start = [[0] * len(out) for _ in paths]
    for s in range(1, size):
        for i in bits(s):
            rest = s ^ (1 << i)
            start[s][i] = sum(start[rest][j] for j in bits(rest & out[i])) if rest else 1
        paths[s] = sum(start[s])
    last = paths
    yield paths[-1]
    for _ in range(1, t):
        nxt = [0] * size
        for s in range(size):
            part = s
            while True:
                nxt[s] += paths[part] * last[s ^ part]
                if not part:
                    break
                part = (part - 1) & s
        last = nxt
        yield last[-1]


def check_blocks():
    for n, codes, poly in [
        (4, ["100111"], lambda z: z**4+4*z**2),
        (6, ["110011110111101", "110001101110111"],
         lambda z: z**6+16*z**4+26*z**2),
        (9, ["110011111110111111111111111111101101",
             "101011111111111111111110001111110111"],
         lambda z: z**9+20*z**7+92*z**5+94*z**3+8*z)
    ]:
        invariants = set()
        for code in codes:
            board = read_code(n, code)
            assert strong(board)
            seq = list(readings(board, n))
            assert seq[:3] == list(slots(board))
            assert seq == [poly(i) for i in range(1, n+1)]
            deg = [x.bit_count() for x in board]
            invariants.add(tuple(sorted(
                (deg[i], sum(deg[j] for j in bits(row))) for i, row in enumerate(board))))
        assert len(invariants) == len(codes)
        print(n, len(codes), seq[:3])
    def defect(z):
        return 2*z*z*(z*z-1)*(z*z-4)
    assert [sum((-1)**(j-u)*comb(j,u)*defect(u) for u in range(j+1))
            for j in range(7)] == [0,0,0,720,2880,3600,1440]
    assert 5*43 == 215 and 32*424 == 2*6784 == 13568
    assert gcd(215, 13568*312*78*3736*1048*224*8) == 1
    assert gcd(13568, 17*187*77) == 1


def total(n, s):
    return (n+1)**2 * (n+s+1) - n*(n+1)*(n+2)//3


def check_allocations():
    for n in range(7):
        for s in range(6):
            left = set()
            for z in range(n+1):
                for i,j,k,l in product(range(n-z+1),range(n-z+1),range(z+1),range(z+s+1)):
                    left.add((5**i*43**j*215**k,32**i*424**j*6784**k*2**l))
            assert len(left) == total(n,s)
    print("all small assignment images passed")


def check_prime(n, s, digits, ports, power):
    p = 187*215**n + 4992*13568**n*2**s
    assert len(str(p)) == digits
    assert check_output(["gp", "-fq", "-s", "128M"],
                        input=f"print(isprime({p}))\n", text=True).strip() == "1"
    assert total(n,s) == ports
    m = 2*n+s
    words = (1 << n)*sum(comb(m,j)*comb(m-j,j)*comb(m-2*j,n-j)
                        for j in range(n+1))
    assert 3*10**power < words < 3*10**(power+1)
    print("digits", digits, "primitive pairs", ports, "hosts > 10^", power,
          "orders", 10*n+s+13, 10*n+s+15)


if __name__ == "__main__":
    constant_checks()
    check_blocks()
    check_allocations()
    check_prime(98, 504, 561, 5586603, 272)
    check_prime(123, 1110, 847, 18338484, 391)
