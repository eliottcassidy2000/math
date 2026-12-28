"""Integer checks for torus-changing-tail.md. No tournament-node totals."""
from fractions import Fraction as Fr
from itertools import permutations
from math import gcd, lcm

F, G, L, R = 249856, 65, 999424, 30420


def marked():
    # Only count at two specified marked events within ordered covers,
    # never summing the number of spanning paths at a node.
    rows, tag = (6, 60, 56, 49, 33, 1), 56
    P = Q = 0
    for w in permutations(range(6)):
        for cut in range(7):
            p = cut < 6 and (tag >> w[cut] & 1)
            q = cut > 0 and not (tag >> w[cut-1] & 1)
            if (p or q) and all((rows[w[i-1]] >> w[i]) & 1
                                for i in range(1, 6) if i != cut):
                P += p
                Q += q
    assert (P, Q) == (113, 86)
    print("Marked events P Q", P, Q)


def residue(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def certificate():
    for d, h in [(164, 20), (65, 8)]:
        rho = Fr(37, 34)**d / 2**h
        assert residue(rho, 13) == 1
        assert Fr(952, 1000) < rho < Fr(1005, 1000)
        assert (rho > 1) == (d == 164)
    print("Multipliers inside (0.952,1.005) and equal to 1 modulo 13")
    for x, y, m, z in [(27792, 26071, 7*1597, 300), (193, 181, 189*1597, 53)]:
        assert gcd(x, m) == gcd(x, y) == 1
        assert ((L-G)*y+(G+R-L)*x) % 1597 == z
    assert 111168 == 4*27792 == 576*193
    assert 104284 == 4*26071 == 576*181+28
    v = 234 + Fr(F*R, G*(G-L))
    assert v == Fr(116917398, 999359)
    w = (23*v-86)/296
    assert w.denominator % 2
    z = residue(w, 1 << 20)
    y = (1 << 20)-1-int(format(z, "020b")[::-1], 2)
    assert z == 190814
    low, high = [F*(113+23*Fr(j, 1 << 20))/296 - 53711 - 193*268
                 for j in (y, y+1)]
    assert Fr(6666, 100) < low < high < Fr(6668, 100)
    print("Low 20 bits, exact local gap", z, low, high)
    assert residue(Fr(L, G), 37) == 31 and residue(Fr(976, G), 37) == 19
    assert (23*234-86) % 8 == 0
    assert gcd(13*5*23*G, 2*17*37*61) == 1


def run(k, x, y, m):
    # Deliberately long singleton words and formal residues. This checks
    # compatibility only, independently of the asymptotic size calibration.
    r, n, u = 36, 58, 164*k
    D = Fr(0)
    for _ in range(n):
        D = (570+976*D)/G
    for _ in range(r):
        D = (R+L*D)/G
    D = 234 + F*D/G
    assert residue(23*D-86, 296) == 0
    assert residue((23*D-86)/296, 1 << 20) == 190814
    P = 1597
    goal = 1+P**2
    base = G**(r+n+1)*23**u
    H, g, a = 2**100, 1, 0
    N = F*L**r * 976**n * 272**u
    rho = Fr(1)
    w = 0
    meshes = []
    ell = N.bit_length()+35*k+128
    S = 1024 + k*(ell+20)
    first = 49 * H*N * 2**S
    for i in range(k+1):
        # a is Q of the exterior. The initial prefix can be chosen
        # modulo m before the iteration, as m is odd.
        gt = base//(g*G)
        vu = 13*y*gt*pow(x, -1, m) % m
        if i == 0:
            a = ((goal-H*F*vu)*pow(13*gt, -1, m) - H*(15210-F))*pow(G,-1,m)-g
            a %= m
        assert (H*F*vu + 13*((g+a)*G+H*(15210-F))*gt-goal) % m == 0
        b = (base//g)*D
        assert b.denominator == 1
        M = H*N
        off = 49*M*2**S + 13*(base + a*(base//g)+H*int(b))
        assert (off-first) % 13 == 0 and gcd(13*M,m) == 1
        for mesh, value in meshes:
            assert (off-value) % (13*gcd(M, mesh)) == 0
        meshes.append((M, off))
        if i == k:
            break
        d, h = (164,20) if rho <= 1 else (65,8)
        rho *= Fr(37,34)**d / 2**h
        assert Fr(952,1000) < rho < Fr(1005,1000)
        E = N//17**d
        e = E//gcd(E,296)
        z0 = residue((23*D-86)/296 - 2**ell*D, e)
        assert (z0 & (2**20-1)) == 190814
        new_H = H*296*(1 << ell)
        new_g = g*23
        new_gt = base//(new_g*G)
        new_vu = 13*y*new_gt*pow(x,-1,m) % m
        new_a = ((goal-new_H*F*new_vu)*pow(13*new_gt,-1,m)
                 - new_H*(15210-F))*pow(G,-1,m) - new_g
        z1 = (new_a-23*a-H*86)*pow(H*296,-1,m) % m
        z = z0 + ((z1-z0)*pow(e,-1,m) % m)*e
        z += ((2**(ell-1)-z+e*m-1)//(e*m))*e*m
        assert 2**(ell-1) <= z < 2**ell
        a = 23*a + H*(86+296*z)
        H, g = new_H, new_g
        S -= ell+h
        w += d
        N = N//272**d * 296**(d-1)
    assert lcm(*(p for p, _ in meshes)) == M*17**w
    print("All-pairs CRT checks", k*(k+1)//2, "direction", x, y)


if __name__ == "__main__":
    marked()
    certificate()
    run(13, 27792, 26071, 7*1597**3)
    run(13, 193, 181, 189*1597**3)
