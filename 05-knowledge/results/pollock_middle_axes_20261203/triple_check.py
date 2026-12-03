"""Examples of the simultaneous three-to-five edit on the Berggren ray."""
def check(a, scale):
    odd = 2*a+1
    even = 2*a*(a+1)
    hyp = even+1
    assert odd**2+even**2 == hyp**2
    left = [scale*n for n in (2*hyp**2, hyp**2, hyp**2)]
    right = [scale*n for n in (2*hyp**2, odd**2, odd**2,
                               even**2-odd*hyp, even**2+odd*hyp)]
    assert min(right)>=2 and sum(left)==sum(right)
    readings = [
        (lambda n: (n**3-n)//6, 0),
        (lambda n: n**3, 0),
        (lambda n: (2*n**3+n)//3, 0),
        (lambda n: 5*n*n*(n-1)//2+n, 5),
        (lambda n: 9*n*n*(n-1)//2+n, 9),
    ]
    for f, coefficient in readings:
        diff = sum(map(f,right))-sum(map(f,left))
        assert diff == coefficient*scale**2*odd**2*(even**2-odd**2)
    return left,right


if __name__ == '__main__':
    for index in (1, 2, 7, 8, 9, 10, 1000):
        left, right = check(index,2)
        if index<=2:
            print(left, 'becomes', right)
