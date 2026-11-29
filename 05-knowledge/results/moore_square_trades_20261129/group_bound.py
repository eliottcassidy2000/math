"""Aggregate abelian-quotient square bounds on 57-branch regular-group charts."""
from math import comb


def floor_for(kernel, zero_sum):
    bounds=[]
    total=comb(57,2)
    extra=int(zero_sum)
    for good in range(total+1):
        bad=total-good
        deg,rem=divmod(2*good,57)
        wedges=57*comb(deg,2)+rem*deg
        squaresum=2*wedges+2*good
        if squaresum>good*(57+kernel-extra):
            continue
        residual=max(0, wedges-good*(kernel-extra))
        if residual>55*bad:
            continue
        if bad==0:
            continue
        a,r=divmod(residual,bad*kernel)
        collisions=max(bad,bad*kernel*comb(a,2)+r*a)
        bounds.append((28*(collisions+collisions%2),good))
    return min(bounds)


if __name__=='__main__':
    for k,zero in ((14,True),(8,True),(1,True),(1,False)):
        print(k, zero, floor_for(k,zero))
    assert floor_for(14,True)[0]==22008
    assert floor_for(8,True)[0]==27216
