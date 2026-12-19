"""Integer and GF(2) checks for GILBREATH-TIE-DODGES and GILBREATH-ALTERNATING-TAIL."""
from itertools import product
from math import comb


def training(word):
    # Return whether the right wing has no simultaneous choices on L steps.
    def works(v):
        for c in word:
            if c == 'L':
                if v[0] == 0:
                    return False
                v = (abs(v[0]-1),)+tuple(abs(a-b) for a,b in zip(v,v[1:]))
            else:
                if v[0] != 0:
                    return False
                v = tuple(abs(a-b) for a,b in zip(v,v[1:]))
        return True
    return works


def coefficients(qs):
    # Negative binomial expansion over the integers.
    v = ()
    for q in reversed(qs):
        v = tuple(comb(i+q, i+1) + sum(
            x*comb(q+i-1-j, q) for j,x in enumerate(v[:i]))
            for i in range(len(v)+1))
    return v


def lift(word, side):
    v = ()
    for c in reversed(word):
        w = [0] if c == side else []
        for a in v:
            w.append((w[-1] if w else 1)+a)
        v = tuple(w)
    return v


def test_train():
    count = searches = found = 0
    for m in range(1,6):
        for qs in product(range(2,6), repeat=m):
            word = ''.join('L'*q+'R' for q in qs)
            check = training(word)
            right = coefficients(qs)
            assert right == lift(word,'R') and check(right)
            assert max(right) >= max(coefficients((2,)*m))
            left = lift(word,'L')
            x = len(left)
            v = left[::-1] + (1,) + right
            for c in word:
                assert v[x] == 1
                if c == 'L':
                    assert v[x-1] == 0 and v[x+1] != 0
                    x -= 1
                else:
                    assert v[x+1] == 0
                v = tuple(abs(a-b) for a,b in zip(v,v[1:]))
            assert v == (1,)
            count += 1
            if m<=3:
                for z in product(range(17), repeat=m):
                    passed = check(z)
                    assert passed == (z == right)
                    searches += 1
                    found += passed
    print('trains, integer trials, fits', count, searches, found)
    print('extremal', coefficients((2,)*10))
    assert training('LRLR')((1,0)) and training('LRLR')((1,2))


def mask(m,x):
    return int(x & m == m)


def test_filter():
    count = 0
    for a in range(2,22):
        for b in range(a,35):
            for d in (0,1):
                v = {t: 53 + (t-a+d)//2 for t in range(a,b+1)}
                for i in range(-16,96):
                    lhs = sum(mask(j,v[j]-i-r) for j in range(a,b+1)
                              for r in range(3)) % 2
                    if a == b:
                        rhs = mask(a-2,v[a]-i-2)^mask(a,v[a]-i-1)
                    else:
                        low = v[a]-1-(v[a+1]-v[a])
                        high = v[b]-2*(v[b]-v[b-1])
                        rhs = mask(a-1,low-i)^mask(b,high-i)
                    assert lhs == rhs
                    assert mask(b,53-i)^mask(b+1,53-i)==mask(b+1,54-i)
                    count += 1
    print('filtered runs', count)


def test_cube():
    count = 0
    for m in range(1<<9):
        level = [(int(mask(m,i) and i%3==0)-int(mask(m,i) and i%3==2),
                  int(mask(m,i) and i%3==1)-int(mask(m,i) and i%3==2))
                 for i in range(-512,512)]
        while len(level)>=2:
            for a,b in level:
                assert a*a+b*b-a*b<=1
                count+=1
            level=[(a+c,b+d) for (a,b),(c,d) in zip(level[::2],level[1::2])]
    print('third-root cubes',count)


if __name__ == '__main__':
    test_train()
    test_filter()
    test_cube()
