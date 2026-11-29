"""Use a single transitive flank on the five-site 11 -> 13 seed for three local targets."""
from itertools import product
from triangle_ports import midpoint


def valuation(x, p):
    if not x:
        return None
    d = 0
    while x % p == 0:
        x //= p
        d += 1
    return d


def template_coefficients(u, v):
    x, y, z = (midpoint(u + (1,)*k + v, ()) for k in (1, 2, 3))
    numerator = z - 3*y + 2*x
    if numerator % 6:
        return None
    c = numerator // 6
    if (y - x - 6*c) % 2:
        return None
    b = (y - x - 6*c) // 2
    return x - 2*b - 3*c, b, c


def word_pairs(n):
    for word in product((0, 1), repeat=n):
        for i in range(n+1):
            u, v = word[:i], word[i:]
            # Leading sources and ones adjacent to the growing run can be absorbed.
            if (u and (not u[0] or u[-1])) or (v and v[0]):
                continue
            yield u, v


def atlas():
    cells = {}
    for n in range(12):
        for u, v in word_pairs(n):
            coeff = template_coefficients(u, v)
            if coeff is None:
                continue
            a, b, c = coeff
            i, j = valuation(c, 2), valuation(b, 3)
            if i is None or j is None or i > 2 or j > 1:
                continue
            m2, m3 = 2**(i+3), 3**(j+1)
            for t in range(10):
                if (93*b*2**t+5368*c*3**t) % 11 == 0:
                    continue
                base2 = (a+c*3**t) % m2
                base3 = (a+b*2**t) % m3
                base11 = (a+b*2**t+c*3**t) % 11
                for x in range(base2, 32, m2):
                    for y in range(base3, 9, m3):
                        cells.setdefault((x,y,base11), (u,v,t,coeff,i+3,j+1))
    assert set(cells) == set(product(range(0,32,2),range(9),range(11)))
    return cells


def choose(target, exponents, cells):
    u,v,t,coeff,e2,e3 = cells[target%32,target%9,target%11]
    a,b,c = coeff
    w, period = 0, 1
    for p, precision, base in zip((2,3,11),exponents,(e2,e3,1)):
        rem, local = 0, 1
        for h in range(base,precision):
            mod=p**(h+1)
            for digit in range(p):
                new = rem+digit*local
                k = t+10*new
                value = a
                if p!=2:
                    value += b*pow(2,k,mod)
                if p!=3:
                    value += c*pow(3,k,mod)
                if (value-target)%mod==0:
                    rem = new
                    break
            else:
                raise AssertionError('No lift at the next digit')
            local *= p
        if local>1:
            w += period*((rem-w)*pow(period,-1,local)%local)
            period *= local
    k = t+10*w
    minimum = max(1,*exponents)
    if k < minimum:
        k += 10*period*((minimum-k+10*period-1)//(10*period))
    modulus = 2**exponents[0]*3**exponents[1]*11**exponents[2]
    assert (a+b*pow(2,k,modulus)+c*pow(3,k,modulus)-target)%modulus==0
    return u,v,k,coeff


if __name__=='__main__':
    target=(1<<60)*((1<<61)-1)
    cells=atlas()
    u,v,k,coeff=choose(target,(60,20,11),cells)
    print('Base cells:',len(cells))
    print('Exponent-61 selector:',u,v,k,coeff)
    # Distinct powers include low and high precisions, including below the base table.
    for age in ((0,0,0),(1,1,1),(8,12,9),(121,20,11)):
        for val in (0,2,4,12,28,496,8128,target):
            choose(val,age,cells)
