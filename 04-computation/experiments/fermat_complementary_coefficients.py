"""Half-interval reciprocity, then a direct test of the row compression."""
from fermat_phase_corrections import check
from itertools import combinations


def count(p, a):
    return sum((v << a) % p > p//2 for v in range(1,(p+1)//2))


def reciprocity():
    cases = 0
    for a in range(1,12):
        size = 2 << a
        for p in range(3,size+2,2):
            q = pow(p,-1,size)
            if q == 1:
                q += size
            check(4*(count(p,a)-count(q,a)) == p-q)
            cases += 1
    print("inverse sign-count pairs", cases)


def row_test(n):
    k = 1 << n
    m = k//2
    P = (1 << k)+1
    seen = set()
    basis = {}
    for r in range(1,P):
        if r in seen:
            continue
        orbit = [(r << i) % P for i in range(2*k)]
        check(len(set(orbit)) == 2*k)
        seen.update(orbit)
        words = [a-1 for a in orbit]

        def coeff(mask):
            return sum((w & mask) == 0 for w in words) % 2

        check(coeff(3) == 1)
        R = [1]
        for j in range(2,m):
            R.append((coeff(3 | (1 << j)) + j + sum(R[1:])) % 2)
        R.append(sum(R[1::2]) % 2)
        R.append(0)
        R.extend(R[-2:0:-1])
        word = words[0]
        E = [((word >> i) ^ (word >> (i+1)) ^ (i == k-1)) & 1
             for i in range(k)]
        # At the seam the bit after the highest is the complemented bit zero.
        E[-1] ^= word & 1
        check(all(R[d] == sum(E[i]*E[(i+d)%k] for i in range(k)) % 2
                  for d in range(k)))
        for i,j in combinations(range(1,k),2):
            val = i+j+sum(R[u-v] for u in range(i) for v in range(j))
            check(coeff(1 | (1 << i) | (1 << j)) == val % 2)
        a = sum(x << i for i,x in enumerate(R[:m-1]))
        while a and a.bit_length() in basis:
            a ^= basis[a.bit_length()]
        if a:
            basis[a.bit_length()] = a
    check(len(basis) == m-1)
    print("index, class count, rank", n, len(seen)//(2*k), len(basis))


if __name__ == "__main__":
    reciprocity()
    row_test(3)
    row_test(4)
