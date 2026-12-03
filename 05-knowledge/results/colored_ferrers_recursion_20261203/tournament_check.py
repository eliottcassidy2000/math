"""Exact small-board and long symbolic-prefix checks for the Fibonacci placement."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import isqrt


def floor_alpha(k):
    # sqrt(5)*k is irrational for k>0.
    return (3*k-isqrt(5*k*k)-1)//2 if k else 0


def macro_prefix(n):
    u, v = 'U', 'UV'
    while len(v) < n:
        u, v = v, v+u
    return v[:n]


def check_word():
    bound = 5000
    word = macro_prefix(bound)
    assert [c == 'V' for c in word] == [
        floor_alpha(i+2)-floor_alpha(i+1) for i in range(bound)]
    a, b = 2, 3
    blue = set()
    while b <= bound:
        blue.add(b)
        a, b = b, a+b
    assert blue == {n for n in range(3,bound+1)
                    if word[:n-2] == word[:n-2][::-1]}
    print('Symbolic and mechanical words agree through', bound, 'tiles.')
    print('Blue orders through', bound, sorted(blue))


def hamilton(n, marks):
    def arc(i,j):
        if i < j:
            return j != i+2 or i not in marks
        return i == j+2 and j in marks

    @cache
    def paths(mask, end):
        previous = mask ^ (1 << end)
        if not previous:
            return 1
        return sum(paths(previous, j) for j in range(n)
                   if previous & (1 << j) and arc(j, end))
    return sum(paths((1 << n)-1, i) for i in range(n))


def check_paths():
    total = 0
    for n in range(3,11):
        for mask in range(1 << (n-2)):
            if mask & (mask << 1):
                continue
            marks = {i for i in range(n-2) if mask & (1 << i)}
            assert hamilton(n,marks) == 3**len(marks)
            total += 1
    assert hamilton(4,{0,1}) == 5
    print('Hamilton subset count agrees on', total, 'admissible boards.')


def all_mirrors(board, n):
    return {k: tuple(board[i,j] ^ board[k-1-j,k-1-i]
                     for i,j in board if j < k and i+j < k-1)
            for k in range(3,n+1)}


def check_fibers():
    for n in range(3,10):
        word = macro_prefix(n-2)
        marks = {i for i,c in enumerate(word) if c == 'V'}
        t = sum(i+2 in marks for i in marks)
        k = len(marks)
        # phi^2 = 3-alpha, irrational when multiplied by k>0.
        assert t == (floor_alpha(k) if k else 0)
        enumerate_fiber(n, marks, 9**t, 3**t if word == word[::-1] else 0)
    enumerate_fiber(5, {0,2}, 9, 3)
    print('Ordinary fiber and blue counts checked by relabeling through order 9.')


def enumerate_fiber(n, marks, expected_total, expected_blue):
    def arc(i,j):
        return (i<j) != (abs(i-j)==2 and min(i,j) in marks)
    tiles = [(i,j) for i in range(n) for j in range(i+2,n)]
    boards = set()
    for order in permutations(range(n)):
        if all(arc(a,b) for a,b in zip(order,order[1:])):
            boards.add(tuple(arc(order[i],order[j]) for i,j in tiles))
    blue = sum(not any(all_mirrors(dict(zip(tiles,b)),n)[n]) for b in boards)
    assert (len(boards), blue) == (expected_total, expected_blue)


def check_reflections():
    for n in range(4,8):
        tiles = [(i,j) for i in range(n) for j in range(i+2,n)]
        counts = {(r,s): Counter() for s,r in combinations(range(3,n+1),2)}
        for mask in range(1 << len(tiles)):
            board = {t: (mask >> i) & 1 for i,t in enumerate(tiles)}
            views = all_mirrors(board,n)
            for (r,s), hist in counts.items():
                hist[views[r]+views[s]] += 1
            both = not any(views[n]) and not any(views[n-1])
            constant = all(board[i,j] == board[i+1,j+1] for i,j in board if j+1<n)
            assert both == constant
        for hist in counts.values():
            assert len(set(hist.values())) == 1
            assert len(hist) == 2**len(next(iter(hist)))
    print('All paired prefix-disagreement syndromes are uniform through order 7.')


if __name__ == '__main__':
    check_word()
    check_paths()
    check_reflections()
    check_fibers()
