"""Actual contact successors, binary placement and independent Pollock flips."""
from itertools import permutations
from math import isqrt
from chan_pak_binary_contact_windows import address, b, beats, by_slots, by_subsets

CORES = (
    ('1030', '1130', 9, 41, 7, 23),
    ('013322', '013222', 23, 71, 23, 37),
    # A and B have arbitrary marked cores. See check_seven().
    (None, None, 29, 91, 29, 49),
    (None, None, 77, 371, 77, 215),
)


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def word(n, suffix):
    return address(n).replace('1', '2') + suffix


def H(n, i=0):
    _, _, h, t, r, k = CORES[i]
    return k+(h+t)*n+(r-h)*(n % 2)+h*b(n)


def profile(w):
    # b belongs to the core. Apex a is inserted at the cut.
    h = t = r = k = 0
    for p in permutations([-1]+list(range(len(w)))):
        bad = [j for j in range(1, len(p)) if not beats(w, p[j-1], p[j])]
        if not bad:
            h += 1
            r += not beats(w, -2, p[0])
        if len(bad) > 1:
            continue
        for j in bad or range(len(p)+1):
            t += j > 0 and not beats(w, -2, p[j-1])
            k += ((j == 0 or not beats(w, -2, p[j-1]))
                  and (j == len(p) or beats(w, -2, p[j])))
    return h, t, r, k


def rev(n, width):
    return int(format(n, '0%db' % width)[::-1], 2)


def check_profiles():
    perm = (5, 1, 2, 3, 0, 4)
    for old, new in [('1021', '1030'), ('1121', '1130')]:
        for i in range(6):
            for j in range(i+1, 6):
                check(beats(old, i-2, j-2) == beats(new, perm[i]-2, perm[j]-2), (i,j))
    for i, (lo, hi, h, t, r, k) in enumerate(CORES[:2]):
        for e, w in [(0, lo), (2, hi)]:
            check(profile(w) == (h, t, r, k+e), w)
            for n in range(257):
                z = word(n, w)
                check(by_slots(z) == H(n, i)+e, (n, w))
                if n < 8:
                    check(by_subsets(z) == H(n, i)+e, (n, w))
    print("two core profiles and marked relabeling passed")


def flip_pair(E, k, p, r):
    m = 1 << k
    s = rev(r, k)
    n = 2*m*p+s
    g = 50*m-9*(p+p%2+r+r%2)
    check(abs(g) == E and H(n+m)-H(n) == g, (E,k,p,r))
    check(H(n) == H(s)+100*m*p-18*p*r+9*b(p), (p,r))
    return (n, n+m) if g > 0 else (n+m, n)


def square_addresses(E, k):
    # All positive unpadded addresses with a flip below their leading bit.
    if k % 3 != 1:
        return
    m = 1 << k
    g = E if k % 6 == 4 else -E
    u = (50*m-g)//9
    for r in range(m):
        for p in (u-r-r%2, u-r-r%2-1):
            if p >= 1:
                yield flip_pair(E, k, p, r)


def pollock(a):
    return 45*a*(3*a+1)//2-1


def check_squares():
    # Compare the inverse against unconstrained prefix addresses.
    for k in range(1, 9):
        m = 1 << k
        controls = {}
        for n in range(2*m, 40*m):
            if n & m:
                continue
            e = abs(H(n+m)-H(n))
            if e % 18 == 8:
                controls.setdefault(e, set()).add(n)
        for e, hits in controls.items():
            check(hits == {min(x,y) for x,y in square_addresses(e,k)
                           if min(x,y) < 40*m}, (k,e))
    for n in (35, 45):
        k = 4
        check(H(n+16)-H(n) == 674, n)
        for m in (n, n+16):
            for d, s in enumerate(CORES[0][:2]):
                check(by_subsets(word(m,s)) == H(m)+2*d, m)
        print("square", n, H(n), H(n)+2, H(n+16), H(n+16)+2)
    a = 3
    prev = set()
    for i in range(24):
        E = pollock(a)
        check(E % 18 == 8, a)
        k = 4
        while 1 << k < E:
            k += 6
        m = 1 << k
        for r in (0, 1, m//2, m-1):
            p = (50*m-E)//9-r-r%2
            x, y = flip_pair(E,k,p,r)
            if i < 4:
                for z in (x,y):
                    for d, s in enumerate(CORES[0][:2]):
                        check(by_slots(word(z,s)) == H(z)+2*d, (a,r))
        if i < 2:
            curr = {H(x) for k in (1,4,7,10,13) for x,y in square_addresses(E,k)}
            check(not any(9*v+d in curr for v in prev for d in (-2,0,2,16,18,20)), E)
            print("small square levels", a, len(curr), min(curr), max(curr))
            prev = curr
        a = 3*a+1


def inverse(target, i=0):
    """Exact single-height inverse. Try one high half for each low half."""
    _, _, h, t, r, k = CORES[i]
    width = max(1, (target.bit_length()+1)//2)
    m = 1 << width
    for s in range(m):
        scale = (h+t)*m-h*rev(s, width)
        a = -((H(s, i)-target)//scale)
        if a >= 0 and H(a*m+s, i) == target:
            yield a*m+s


def check_inverse():
    for i in (0,1):
        D = {}
        for n in range(256):
            D.setdefault(H(n,i), set()).add(n)
        for v, hits in D.items():
            check({x for x in inverse(v,i) if x < 256} == hits, v)
    for a, d, delta in ((1001,8,0),(463,7,2)):
        for k in range(5, 71):
            x = (a << k)+d
            y = (9*a << k)+d
            check(H(y) == 9*H(x)+delta, (a,k))
    print("exact inverse and both dyadic families passed")


def baseline(X, residue=23, choices=(0,1)):
    """Construct a cube-root approximation. X must be sufficiently large."""
    options = []
    for i in choices:
        _, _, h, t, _, _ = CORES[i]
        j = (X*h//(t*t)).bit_length()-1
        power = 1 << j
        margin = min(X*h-power*t*t, power*(t+h)**2-X*h)
        if margin > 0:
            options.append((margin, i, j))
    _, i, j = max(options)
    _, _, h, t, _, _ = CORES[i]
    c = 1+(j % 2)
    w = (j+1)//2
    m = 1 << w
    r = (X.bit_length()-1)//6
    L = 1 << r
    sign = -1 if 4*c*X*h >= (2*t+h)**2*m*m else 1
    lowbit = int(sign > 0)
    goal = isqrt(4*c*X*h-1)+1
    S = ((goal-t*m+h*L-1)//(h*L)+1)*L-1
    if i == 0 and c == 1:
        while (23+50*(m*(S+1)-1)-2*lowbit-residue) % 3:
            S += L
    A = h*(S+1)+t*m
    delta = isqrt(A*A-4*c*X*h)
    u = (A+sign*delta+c*h)//(2*c*h)
    v = S-c*u
    check(0 <= v < m and u > 0, (X,i,u,v))
    n = u*m+(m-1-rev(v,w))
    check(n % 2 == lowbit, (X,lowbit))
    for d in range(r-c+1):
        check((n >> (w+d) ^ n >> (w-c-d)) & 1 == 0, d)
    if i == 0 and c == 1:
        check((H(n,i)-residue)%3 == 0, (n,residue))
    return i,n,w,c,r


def select(X, residue, M, digits, choices=(0,1)):
    """Find a marked pair in the specified palindrome band, or return None."""
    i,n,w,c,r = baseline(X, residue, choices)
    mask = (1 << w) | (1 << (w-c))
    if (H(n,i)-residue) % 4:
        n ^= mask
    check((H(n,i)-residue) % 4 == 0, X)
    check(4+digits+2 <= r-c+1, r)
    for z in range(1 << digits):
        a = n ^ (z << (w+4)) ^ (rev(z,digits) << (w-c-4-digits+1))
        value = H(a,i)
        if (value-residue) % (4*M) == 0:
            for tag, suffix in enumerate(CORES[i][:2] if i < 2 else ()):
                check(by_slots(word(a,suffix)) == value+2*tag, (i,a))
            return i,a,value-X
    return None


def check_matchings():
    for e, want in ((674, [56447]), (6974, [46817,6076097]), (65564, [])):
        # v >= u+1 forces 2u+1 <= e/2.
        candidates = [2*u*u-1 for u in range(1, (e-2)//4+1)
                      if isqrt(u*u+e//2)**2 == u*u+e//2]
        check(candidates == want, (e, candidates))
        for x in candidates:
            check(not list(inverse(x)), x)
    n = 2019755
    check((n ^ (n-128)) == 128, n)
    for a in (0,1):
        for j, suffix in enumerate(CORES[0][:2]):
            x = 85824625 + a*65564 + 2*j
            check(by_slots(word(n-128*a, suffix)) == x, (a,j))
    check(2*85824625 + 65564 + 2 == 13104**2, 'diagonal')


def check_seven():
    from chan_pak_remarking_23_and_seven import A, B, A7, B7, data
    for i, pair, tags, big, mask in ((2, A, 118, A7, 502), (3, B, 222, B7, 478)):
        _, _, h, t, r, k = CORES[i]
        for j, rows in enumerate(pair):
            check(data(rows, tags) == (h,t,h-r,k+2*j), (i,j))
        check(data(big,mask) == (7*h,7*t,7*(h-r),7*k), i)
    check(91**2*308 < 371**2*29 < 120**2*308 < 2*91**2*308 < 448**2*29, 'seven')
    seen = set()
    for j in range(768):
        X = (256+j) << 192
        i,n,w,c,r = baseline(X, choices=(2,3))
        seen.add((i,c))
        check(abs(H(n,i)-X)**3 <= 1000**3*X, (i,j))
        if i == 3:
            check(H(n,i) % 7 == 5, n)
    check(len(seen) == 4, seen)
    seen = set()
    for j in range(768):
        X = (256+j) << 192
        i,n,w,c,r = baseline(X, choices=(2,3))
        if (i,c) not in seen:
            seen.add((i,c))
            hit = select(X, 23, 11*29*61, 21, (2,3))
            check(hit is not None and hit[0] == i, (i,c,j))
            print("seven", j, i, c, hit[1], hit[2])
        if len(seen) == 4:
            break


def check_placement():
    # Exact interval overlaps in the phase 2^j for X.
    check(41**2*23 < 71**2*9 < 50**2*23 < 2*41**2*23 < 94**2*9, 'overlap')
    observed = set()
    for p in range(80, 210, 13):
        for j in range(64):
            X = ((64+j) << (p-6))+j**2
            i,n,w,c,r = baseline(X)
            observed.add((i,c))
            check(abs(H(n,i)-X)**3 <= 1000**3*X, (p,j))
    check(len(observed) == 4, observed)
    for X in (10**60, 13*10**59, 2*10**60, 3*10**60):
        result = select(X, 23, 27*23*61, 21)
        check(result is not None, X)
        print("placement", X//10**59, result)


if __name__ == '__main__':
    check_profiles()
    check_squares()
    check_inverse()
    check_matchings()
    check_seven()
    check_placement()
