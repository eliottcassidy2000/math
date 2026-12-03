"""Exact phase comparisons, color decoding, circular automorphisms and degrees."""
from bisect import insort
from itertools import permutations
from math import isqrt
import sys


def floor_alpha(m):
    return (3*m-isqrt(5*m*m)-1)//2 if m else 0


def round_trip(limit):
    word = 'C'
    rules = {'A': 'B', 'B': 'CA', 'C': 'CA'}
    while len(word) < 2*limit:
        word = ''.join(rules[c] for c in word)
    count = 0
    toward = [False]
    for m, c in enumerate(word[:2*limit-1], 1):
        count += c == 'A'
        assert count == floor_alpha(m+1)
        if m % 2:
            toward.append(count % 2 == 0)
    lifted = [0]
    for d in range(1, limit+1):
        # Forward means even; the unknown integer can rise by at most one.
        lifted.append(lifted[-1]+(bool(lifted[-1] % 2) == toward[d]))
        assert lifted[-1] == floor_alpha(2*d)
    is_a = [False]+[lifted[i+1]//2 > lifted[i]//2 for i in range(1,limit)]
    restored = ''.join('A' if is_a[i] else 'C' if is_a[i+1] else 'B'
                       for i in range(1,limit-1))
    assert restored == word[:limit-2]
    return toward


def period(s):
    # Prefix function computes the least circular period in linear time.
    longest = [0]*len(s)
    for i in range(1,len(s)):
        j = longest[i-1]
        while j and s[i] != s[j]:
            j = longest[j-1]
        longest[i] = j+(s[i] == s[j])
    candidate = len(s)-longest[-1]
    return candidate if len(s) % candidate == 0 else len(s)


def main(limit):
    if limit < 3:
        raise ValueError('Choose a cutoff of at least three.')
    toward = round_trip(limit)
    fib = {1}
    x, y = 1, 2
    while y <= limit:
        fib.add(y)
        x,y = y,x+y
    # Distinct integer bins prove the sort equals exact irrational phase order.
    scale = 16*limit**2
    keys = [floor_alpha(scale*i)-scale*floor_alpha(i) for i in range(limit)]
    assert len(set(keys)) == limit
    circle = []
    star_degree = 0
    partial = []
    for n in range(1,limit+1):
        insort(circle,(keys[n-1],n-1))
        if n > 1:
            star_degree += toward[n-1]
        score = [star_degree]
        for d in range(1,n):
            score.append(score[-1]+1-toward[d]-toward[n-d])
        assert (len(set(score)) == 1) == (n in fib and n % 2 == 1)
        circular = [score[i] for _,i in circle]
        order = n//period(circular) if n >= 3 else 1
        if n <= 8:
            def arc(i,j):
                return toward[j-i] if i<j else not toward[i-j]
            edges = [(i,j) for i in range(n) for j in range(i+1,n)]
            brute = sum(all(arc(i,j) == arc(p[i],p[j]) for i,j in edges)
                        for p in permutations(range(n)))
            assert brute == order
        if n in fib:
            assert order == (n if n%2 else 1)
            assert max(score)-min(score) <= 1
        if 1 < order < n:
            partial.append((n,order))
    print(f'Exact through {limit}. Nontrivial proper rotation groups: {partial}')


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv)>1 else 2048)
