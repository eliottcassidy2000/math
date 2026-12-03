"""The Collatz parity words on the actual five-address affine group."""
from collections import Counter
from itertools import permutations
from math import comb, prod


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def compose(g,h):
    a,b = g
    c,d = h
    return a*c % 5,(a*d+b) % 5


def power(g,n):
    h = 1,0
    for _ in range(n):
        h = compose(g,h)
    return h


def trace(g):
    return sum((g[0]*i+g[1]) % 5 == i for i in range(5))-1


def determinant(rows):
    n=len(rows)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)) *
               prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def main():
    even,odd = (3,0),(4,3)
    check(compose(odd,power(even,2))==(1,3),'translation generator')
    M=[[0]*5 for _ in range(5)]
    for a,b in (even,odd):
        for j in range(5):
            M[(a*j+b)%5][j]+=1
    for x in range(6):
        characteristic=determinant([[x*(i==j)-M[i][j] for j in range(5)] for i in range(5)])
        check(characteristic==x*(x-2)*(x-1)*(x*x+x-1),'characteristic polynomial')
    group=[(a,b) for a in range(1,5) for b in range(5)]
    counts=Counter({(1,0):1})
    lucas_old,lucas=2,1
    for k in range(1,71):
        following=Counter()
        for g,n in counts.items():
            for h in (even,odd):
                following[compose(h,g)]+=n
        counts=following
        value=sum(n*trace(g) for g,n in counts.items())
        check(value==1+(-1)**k*lucas, 'complete parity-word trace')
        if k==27:
            eligible=sum(n for (a,b),n in counts.items() if a==1)
            check((eligible,counts[(1,0)],value)==(33558528,6623865,-439203),'27 census')
        lucas_old,lucas=lucas,lucas_old+lucas
    n,step,g=27,0,(1,0)
    first_repeat=None
    while n!=1:
        g=compose(odd if n%2 else even,g)
        n=(3*n+1)//2 if n%2 else n//2
        step+=1
        check(n%5==(g[0]*27+g[1])%5,'actual address')
        if step>1 and g==odd and first_repeat is None:
            first_repeat=step,n
    check(first_repeat==(27,251) and step==70,'shortcut orbit')
    n=27
    whole=[n]
    while n!=1:
        n=3*n+1 if n%2 else n//2
        whole.append(n)
    check((len(whole)-1,max(whole))==(111,9232),'ordinary Collatz orbit')
    for g in group:
        check(trace(power(g,27))==trace(g),'27th-power character')
        chi=trace(g);chi2=trace(power(g,2))
        # nu sends a primitive multiplier to i. The indicated sums are real integers.
        chi_odd_chars = {1:2, 2:0, 3:0, 4:-2}[g[0]]
        chi_even_chars = 2 if g[0] in (1,4) else 0
        check((chi*chi-chi2)//2 == chi+chi_odd_chars,'exterior square')
        check((chi*chi+chi2)//2 == 2*chi+chi_even_chars,'symmetric square')
    print("At length 27: 33,558,528 translations, 6,623,865 identities, signed trace -439,203.")
    print("On input 27 the first return to the step-one affine map occurs at step 27, value 251.")


if __name__=='__main__':
    main()
