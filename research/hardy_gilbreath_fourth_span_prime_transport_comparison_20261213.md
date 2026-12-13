# Comparing two consecutive-prime reset windows at cap 32

[The seminar's fourth-span example](https://github.com/eliottcassidy2000/math/blob/3feb5247d18636d7be99ab5e7a6e96000ab4d2c7/research/gilbreath_fastest_reset_third_admissible_prime_span_20261213.md#fourth-span-a-second-jump-after-the-two-other-prime-wheels-fill) starts at 2,201,051 and has gaps (32,16,8,12,18). Direct trial-division replay finds its reset boundary binary at depths 5–14, with five ones. Eleven columns immediately left are jointly binary by depth 14; twelve never are before that reset boundary first goes nonbinary at depth 15. For the [span-78 packet](https://github.com/eliottcassidy2000/math/commit/bd515ee0e7cce81083ec610bda1bdf8e5f2d1107) starting at 11,649,731, all 32 tested columns immediately left are first jointly binary at depth 24 and stay binary through depth 2048. These are finite local windows; the comparison neither attributes the entire prefix's cooling to the packet nor identifies a general best span.

```python
from math import isqrt

def prime(n):
    return n == 2 or (n > 2 and n % 2 and
                      all(n % k for k in range(3, isqrt(n)+1, 2)))

def profile(start,h):
    r=32
    p=[start]
    while len(p)<r+2:
        n=p[0]-2
        while not prime(n): n-=2
        p.insert(0,n)
    while len(p)<h+r+2:
        n=p[-1]+2
        while not prime(n): n+=2
        p.append(n)
    a=[(b-a)//2 for a,b in zip(p,p[1:])]
    first=[None]*(r+1)
    ones=0
    for t in range(h+1):
        if t>=5:
            strip=a[:r+1][::-1]
            if strip[0]>1: return t,ones,first
            ones+=strip[0]
            for j,n in enumerate(strip):
                if n>1: break
                if first[j] is None: first[j]=t
        a=[abs(y-x) for x,y in zip(a,a[1:])]
    return h+1,ones,first

end, ones, first=profile(2201051,15)
assert (end,ones,first[11],first[12])==(15,5,14,None)
end, ones, first=profile(11649731,2048)
assert (end,ones,first[32])==(2049,1025,24)
```
