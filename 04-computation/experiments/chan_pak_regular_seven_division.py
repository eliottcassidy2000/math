"""Endpoint obstruction to rescaling a regular seven terminal by one third."""


def parameters(rows):
    n = len(rows)
    all_bits = (1 << n)-1
    dp = [[0]*n for _ in range(1 << n)]
    for i,r in enumerate(rows):
        assert r <= all_bits and not (r>>i & 1)
        assert all(((r>>j)^(rows[j]>>i))&1 for j in range(i))
        dp[1 << i][i] = 1
    for s,counts in enumerate(dp):
        for i,v in enumerate(counts):
            options = rows[i] & ~s
            while options:
                t = options & -options
                dp[s|t][t.bit_length()-1] += v
                options -= t
    paths = [sum(c) for c in dp]
    paths[0] = 1
    two = sum(x*y for x,y in zip(paths, reversed(paths)))
    weights = [sum(c[i]*k for c,k in zip(dp,reversed(paths))) for i in range(n)]
    return paths[-1], two, weights, dp[-1]


def main():
    seven = [104,81,35,70,13,26,52]
    assert parameters(seven) == (189,2016,[261]*7,[27]*7)
    cases = [(246,252,248,49,224,192,136,8),(166,252,248,241,225,192,1,64)]
    totals = []
    for rows in cases:
        h,k,weights,ends = parameters(rows)
        starts = parameters([255 ^ r ^ (1 << i) for i,r in enumerate(rows)])[-1]
        assert h == 63 and k == 1872 and min(starts+ends) > 0
        assert sorted(weights) not in totals
        totals.append(sorted(weights))
        matches = []
        for mask in range(1,256):
            c = sum(x for i,x in enumerate(weights) if mask >> i & 1)
            v = sum(x for i,x in enumerate(starts) if mask >> i & 1)
            for width in range(5):
                for t in range(1,8):
                    for a in (None,0,1):
                        target = 87*t if a is None else 174*t+63*a
                        x,r = divmod(target-(c << width),63)
                        if not r and 0 <= x < 1 << width:
                            matches.append((target,mask,width,x,v))
        print('Endpoint weights',weights,'matches',matches)
        assert all(width == x == 0 and 0 < v < 63 for _,_,width,x,v in matches)
        assert [r[0] for r in matches] == ([870] if len(totals)==1 else [759,1281])


if __name__ == '__main__':
    main()
