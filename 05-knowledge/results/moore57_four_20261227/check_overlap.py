"""Integer capacity bounds for arbitrary matchings, no external dependencies."""
def cap(a,b,c):
    return min(b*c-t*(min(71,b+c-t)-a) for t in range(c+1))


def screen(m):
    count = 0
    surviving = []
    for a in range(36,57):
        for b in range(1,a+1):
            for c in range(1,b+1):
                count += 1
                if (50-2*m)*70 > 56*(c-1):
                    continue
                if a*(53-m)>cap(a,b,c)+(56-b)*(56-c):
                    continue
                if (71-c)*max(0,a+b-71)>168+m*min(56,127-2*c):
                    continue
                surviving.append((a,b,c))
    print("m",m,"profiles",count,"survivors",len(surviving),surviving[:3])
    return surviving


if __name__ == '__main__':
    assert not screen(12)
    assert not screen(13)
    for a in range(2,36):
        for q in range(1,a):
            if (56-3)*q<=12*a:
                assert 3*q<a-1
        if 56%a==0:
            assert a in (2,4,7,8,14,28)
            assert not 41%(56//a)==0
    assert 54*44>56*42
    print("44 x 54 =",44*54,">",56*42,"= 56 x 42")
