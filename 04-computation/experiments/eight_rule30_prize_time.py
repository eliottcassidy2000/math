"""Finite certificate for Rule 30 time bounds. Usage: python3 script.py bits"""
import hashlib
import sys
from math import isqrt
from pathlib import Path


def require(x):
    if not x:
        raise ArithmeticError('certificate failure')


def dot_square(sets, width):
    return len(sets) * width**2 + 2 * sum(
        (width - 2 * (x ^ y).bit_count())**2
        for i, x in enumerate(sets) for y in sets[:i])


def gram(bits, k, m):
    # bit rows packed as integers, transposing when needed
    a, b = 1 << k, 1 << (m - 1 - k)
    if a > b:
        words = [bits[j * a:(j+1) * a] for j in range(b)]
    else:
        words = [bits[i::a] for i in range(a)]
    vec = [int.from_bytes(w, 'little') for w in words]
    d, w = min(a, b), max(a, b)
    v = dot_square(vec, w)
    require((a*b)**2 <= d*v <= d*(a*b)**2)
    if d <= 4 and a*b <= 1024:
        require(v == sum(sum(1 if x == y else -1 for x, y in zip(r,s))**2
                         for r in words for s in words))
    return (d,v)


def flipcount(bits,k):
    step = 1 << k
    ref = int.from_bytes(bits[step:2*step], 'little')
    mask = ((ref ^ int.from_bytes(bits[:step], 'little')) >> (4*step)) << (4*step)
    for i in range(2*step, len(bits), step):
        mask |= ref ^ int.from_bytes(bits[i:i+step], 'little')
    return mask.bit_count()


def evidence(bits, m):
    shell = bits[1 << (m-1):1 << m]
    return [gram(shell,k,m) for k in range(1,m) ]


def lower_bound(state_count, cert, reached, m, errors=0):
    # total number of steps over 2^(m-1) inputs
    n = 1 << (m-1)
    result = n
    require(state_count >= 2)
    for k, (d, g) in enumerate(cert,1):
        forced = reached[k] if not errors else 0
        # j=0 includes the empty transcript unless a crossing is forced
        r = 0 if forced==n else 1
        inc, j = state_count, 0
        while r < d or j == 0:
            cap = (r*n+isqrt(r*(d-r)*(d*g-n*n))) // d
            if errors:
                cap += 1  # use an upper bound on real spectral mass
                cap = (cap+4*errors+isqrt(cap**2+8*cap*errors))//2
            result += max(forced if j == 0 else 0, n-cap)
            r += inc
            inc *= state_count
            j += 1
    return result


def paired_word(n):
    width = max(0, n.bit_length() - 1)
    return sum((n >> i) & (n >> (width - 1 - i)) & 1
               for i in range(width // 2)) & 1


def main():
    data = Path(sys.argv[1]).read_bytes()
    require(hashlib.sha256(data).hexdigest() ==
       '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    m = 23
    require(len(data)==1<<m and set(data)=={0,1})
    n = 1 << (m-1)
    flips = {k:flipcount(data,k) for k in range(12,m)}
    print('flip counts',flips)
    require(flips[18] == 1<<18)
    reached = {k: n if k<=18 else flips[k] * (n>>k) for k in range(1,m)}
    reached[m]=0
    # Small direct path verifies the packed moment implementation.
    for ell in range(2,10):
        evidence(data,ell)
    control = bytes(paired_word(i) for i in range(1 << 13))
    for ell in range(2, 14):
        require(all(d*g == 1 << (2*ell-2)
                    for d,g in evidence(control,ell)))
    cert = evidence(data,m)
    print('central Gram moment',cert[10][1])
    require(n*n > 1024*cert[10][1])
    require(all(g <= 2*h and h <= 2*g for (_,g),(_,h) in zip(cert,cert[1:])))
    require(all(d*g<=2*n*n for d,g in cert))
    require(list(data[2:4]+data[16:18])==[0,1,1,0])
    print('states, exact steps, worst input lower, steps with 10% errors')
    for q in [2,3,4,8,16,32,64,128,256,512,1024,2048]:
        total = lower_bound(q,cert,reached,m)
        print(q,total,(total+n-1)//n,lower_bound(q,cert,reached,m,n//10))


if __name__ == '__main__':
    main()
