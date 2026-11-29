"""Check six explicit order-nine classes in the pure-symmetry family."""
from functools import cache
from itertools import permutations

@cache
def half(n):
    if n==0:return ((),)
    return tuple((a,)+s for a in (1,3) if n>=a for s in half(n-a))

def pure_words(n):
    return {s+((c,) if c else ())+s[::-1]
            for c in (0,1,3,5) if n>=c and (n-c)%2==0
            for s in half((n-c)//2)}

def arc(i,j):
    return (j-i)%5 in (1,2)

assert [len(pure_words(n)) for n in range(3,13)] == [2,1,3,2,4,3,6,4,9,6]
paths=[(0,)+p for p in permutations(range(1,5))
       if all(arc(i,j) for i,j in zip((0,)+p,p))]
assert paths == [(0,1,2,3,4),(0,2,3,4,1),(0,2,4,1,3)]
for p in paths:
    for k in range(5):
        assert (p[k]+p[-1-k])%5==p[-1]
    for i,j in permutations(range(5),2):
        assert arc(i,j) == arc((p[-1]-j)%5,(p[-1]-i)%5)
print("Order-nine pure classes from these blocks:", sorted(pure_words(9)))
