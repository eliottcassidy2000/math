"""Independent adjacency DP check for both the two-apex transfer and the slot splice."""
from itertools import product
from chan_pak_spliced_independent_apices import response
from chan_pak_two_apex_23_61 import transfer


def board(w, terminal):
    # Direct labelling 0,...,n-1 along chain, n=a, n+1=b, then the terminal.
    n = len(w)
    a, b = 1 << n, 2 << n
    block = ((1 << len(terminal))-1) << (n+2)
    r = [sum(1<<j for j in range(i+1,n)) | block for i in range(n)]
    r += [b, 0]
    for i,letter in enumerate(w):
        for k,bit in ((n,2),(n+1,1)):
            x,y = (k,i) if letter & bit else (i,k)
            r[x] |= 1 << y
    r.extend((x << (n+2)) | a | b for x in terminal)
    for i,v in enumerate(r):
        assert not v >> i & 1
        assert all((v>>j & 1) != (r[j]>>i & 1) for j in range(i))
    return r


def paths(rows):
    # dp[S][i] counts traversals of S finishing at i. No gap or apex factors.
    n = len(rows)
    dp = [[0]*n for _ in range(1<<n)]
    for i in range(n):
        dp[1<<i][i] = 1
    for s in range(1,(1<<n)-1):
        for i,v in enumerate(dp[s]):
            if not v:
                continue
            options = rows[i] & ~s
            while options:
                add = options & -options
                dp[s|add][add.bit_length()-1] += v
                options -= add
    return sum(dp[-1])


def main():
    # The three chains have K_j = j**n. A directed triangle has K_j = j**3+2*j.
    cases = [((0,), (1,2,3)), ((2,0), (1,4,9)),
             ((6,4,0), (1,8,27)), ((2,4,1), (3,12,33))]
    tests = 0
    for n in range(6):
        for w in product(range(4),repeat=n):
            raw, *coeff = transfer(w)
            assert raw == paths(board(w, ())), w
            assert tuple(coeff) == response(w), w
            for rows,counts in cases:
                actual = paths(board(w,rows))
                assert actual == sum(x*y for x,y in zip(coeff,counts)), (w,rows)
            tests += 1
    assert tests == 1365
    print("Words, terminals per word, total direct Hamilton DPs", tests, len(cases), tests*(len(cases)+1))


if __name__ == '__main__':
    main()
