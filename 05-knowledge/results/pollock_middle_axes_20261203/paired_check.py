"""Rows for an infinite algebraic family and an exact prime witness in the gap."""
from math import prod, gcd, isqrt


def F(x):
    return (x**3-x)//6


def O(x):
    return (2*x**3+x)//3


def heights(t):
    a = [7*t+3, 5*t-2, 5*t, 8*t-4, 8*t-2]
    b = [7*t+3, 14*t-6, 14*t-6, 14*t-4, 14*t+5]
    n = t*(539*t*t-287*t+232)//2-8
    assert min(a+b)>=2 and sum(map(F,a))==n and sum(map(F,b))==7*n
    return n


prime = 269500000000000002027900000000000005086438750000000004252659609
factors = {
    prime: [8543773856729942780393879883640289117433299],
    8543773856729942780393879883640289117433299: [990467639314855411592149302531913878673],
    990467639314855411592149302531913878673: [2449698135105431678345173],
    2449698135105431678345173: [903129661531,27015403],
    903129661531: [36226621], 36226621: [643,313], 27015403: [1667,73],
}


def certify(n):
    if n<10000:
        assert n>=2 and all(n%d for d in range(2,isqrt(n)+1))
        return
    qs=factors[n]
    f=prod(qs)
    assert len(qs)==len(set(qs)) and (n-1)%f==0 and f*f>n
    assert pow(2,n-1,n)==1
    for q in qs:
        certify(q)
        assert gcd(pow(2,(n-1)//q,n)-1,n)==1


if __name__=='__main__':
    # Four distinct evaluations also certify the two degree-three identities.
    for t in range(1,5):
        heights(t)
    assert all((539*i**3-287*i**2+232*i-16)%19 for i in range(19))
    assert heights(100000000000000000251)==prime
    certify(prime)
    octa_rows = [
        [281282515469119078080,355469633462630061744,355469633462630061887,
         187634470263873000321,523304796661387123310,198701905281723563383,512237361643536560248],
        [659735829339691415368,679988946379336547617,679988946379336547632,
         322252059734557653873,1037725833024115441376,498783173771926233602,861194718986746861647],
    ]
    for n,rows in zip([prime,7*prime],octa_rows):
        assert len(rows)==7 and min(rows)>0 and sum(map(O,rows))==n
    print('Cubic identity, common tetrahedral row, primality, and both seven-octahedral sums verified.')
