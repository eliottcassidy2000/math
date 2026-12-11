"""Check the one-output FRACTRAN time and eventual single-token cycle theorem."""
from itertools import permutations, product
from math import gcd


def classify(program, n, primes):
    def valuation(x, p):
        answer = 0
        while x % p == 0:
            answer += 1
            x //= p
        return answer

    count = sum(valuation(n,p) for p in primes)
    bound = (3*len(primes)-1)*count
    visited, path = {}, []
    while n not in visited:
        assert len(path) <= bound+len(primes)
        visited[n] = len(path)
        path.append(n)
        for a,b in program:
            if n % b == 0:
                n = (n//b)*a
                break
        else:
            assert len(path)-1 <= bound
            return 0
    start = visited[n]
    cycle = path[start:]
    assert start <= bound and len(cycle) <= len(primes)
    background = gcd(*cycle)
    moving = [x//background for x in cycle]
    assert all(p in primes for p in moving) and len(set(moving)) == len(cycle)
    return len(cycle)


if __name__ == '__main__':
    primes = (2,3,5)
    rules = [(a,b) for a in (1,*primes) for b in (2,3,5,4,6,9,10,15)
             if gcd(a,b) == 1]
    inputs = [2**i*3**j*5**k for i,j,k in product(range(3),repeat=3)]
    tests = 0
    periods = set()
    for size in (1,2,3):
        for program in permutations(rules,size):
            for n in inputs:
                periods.add(classify(program,n,primes))
                tests += 1
    assert periods == {0,2,3}
    print(f'{tests} ordered-program/input pairs; halt or single-token periods 2 and 3')
