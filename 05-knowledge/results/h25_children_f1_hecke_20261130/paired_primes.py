"""Integer primality certificates and the two labelled board orders at each prime."""
from math import isqrt, prod
from children import PORTS, EXTRA_PORTS, require

# Full Lucas order certificates. Smaller factors are proved prime by trial division.
CERTIFICATES = {
    155349881: (6, {2: 3, 5: 1, 7: 1, 554821: 1}),
    492249491: (2, {2: 1, 5: 1, 49224949: 1}),
    8831418697: (15, {2: 3, 3: 2, 41: 1, 2991673: 1}),
    9126805537: (5, {2: 5, 3: 2, 23: 1, 79: 1, 107: 1, 163: 1}),
    13907513149: (2, {2: 2, 3: 1, 283: 1, 4095263: 1}),
    36507222043: (3, {2: 1, 3: 1, 1847: 1, 3294281: 1}),
    73014444071: (14, {2: 1, 5: 1, 47: 1, 155349881: 1}),
    2336462209033: (5, {2: 3, 3: 1, 7: 1, 13907513149: 1}),
    8861249266817: (3, {2: 7, 827: 1, 1871: 1, 44741: 1}),
    9345848836127: (5, {2: 1, 11: 1, 863: 1, 492249491: 1}),
    9345848836133: (2, {2: 2, 2336462209033: 1}),
    37383395344409: (3, {2: 3, 78157: 1, 59788943: 1}),
    74766790688803: (2, {2: 1, 3: 1, 17: 1, 83: 1, 8831418697: 1}),
    4785074604081181: (10, {2: 2, 3: 3, 5: 1, 8861249266817: 1}),
}


def prove_prime(n):
    if n < 10**8:
        return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))
    base, factors = CERTIFICATES[n]
    return (prod(q**e for q, e in factors.items()) == n-1
            and all(prove_prime(q) for q in factors)
            and pow(base, n-1, n) == 1
            and all(pow(base, (n-1)//q, n) != 1 for q in factors))


def main():
    ports = {a: (len(rows), slope) for rows, _, a, slope in PORTS + EXTRA_PORTS}
    residues = set()
    for a, k in zip(range(25, 40, 2), (40, 30, 47, 38, 28, 41, 38, 31)):
        prime = a + (34 << k)
        require(prove_prime(prime), "prime certificate")
        require(prime > 4294969295, "beyond the certified prefix")
        require(all(g % prime for g in (34359738421, 34359739333, 7*4908534053)),
                "independent of the earlier composite generators")
        residues.add(prime % 16)
        orders = []
        for multiple in (1, 7):
            size, slope = ports[multiple * a]
            width = multiple * (34 << k) // slope
            require(width * slope == multiple * (34 << k), "spacer normalisation")
            require(width > 1 and width & (width-1) == 0, "power of two")
            orders.append(size + width.bit_length())  # Core, log2(width) spacers, terminal.
        print(a, k, prime, 7*prime, *orders)
    require(residues == set(range(1, 16, 2)), "odd residues")


if __name__ == "__main__":
    main()
