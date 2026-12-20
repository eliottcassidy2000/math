"""Check the sign-correlation and two positive Collatz lifts."""
from fermat_phase_corrections import check, certify
from fermat_multiplicative_degree import coordinate


def quadratic(q):
    certify(q)
    # The product's other prime component is unused by this sign.
    squares = bytearray(q)
    for x in range(1,(q+1)//2):
        squares[(x*x) % q] = 1
    check(sum(squares) == (q-1)//2)
    unequal = sum(a != b for a,b in zip(squares[1:-1],squares[2:]))
    check(2*unequal == q-1)
    print("quadratic signs, q, different, eligible",q,unequal,q-2)


def phases(p, size):
    certify(p)
    phase = coordinate(p,size)
    m = size//2
    check((p-1)%size == 0)
    for t in range(1,p):
        R = []
        for c in range(size):
            different = sum(((phase(x)+c)%size >= m) != ((phase(x+t)+c)%size >= m)
                            for x in range(1,p) if (x+t)%p)
            R.append(p-2-2*different)
        check(sum(R) == -size)
    print("local phase average, p, size, shifts",p,size,p-1)


def lifts(n):
    k = 1 << n
    P = (1 << k)+1
    b = 12
    B = 2*b+1
    for z in range(2,66):
        for sign in (-1,1):
            u = (z-sign)*pow(2,-B,P)%P
            w = (1 << B)*u + sign
            check(w%P == z and w > 0)
            for i in range(1,b+1):
                w = 3*w+1
                v = (w & -w).bit_length()-1
                w >>= v
                check(v == (1 if sign == -1 else 2))
                check(w == (3**i*u << (B-v*i))+sign)
    print("positive lifts, index, starts, length",n,128,b)


if __name__ == "__main__":
    for q in (6700417,274177):
        quadratic(q)
    for p,size in ((17,4),(41,8),(97,16)):
        phases(p,size)
    for n in (5,6,7,8):
        lifts(n)
