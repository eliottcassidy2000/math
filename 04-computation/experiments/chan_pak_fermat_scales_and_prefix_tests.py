"""Checks for root windows, universal interval refinement and exact Fermat tests."""
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("prefix certificate failed")


def refine():
    # Coordinates measured in units 1/(1000*1024).
    D=1024
    U=1000*D
    windows=[(105,129),(741,759)]
    check(1414**2 < 2*1000**2 < 1415**2)
    groups=[]
    for lo,hi in [(1000,1000),(1414,1415)]:
        masks=[]
        for p in range(D):
            live=0
            for j in range(64):
                a=1000*p+2*j*lo
                b=1000*(p+1)+2*(j+1)*hi
                for i in range(6):
                    # [a,b] meets [k*D,l*D]+t*U for an integer t iff
                    # floor((b-k*D)/U) >= ceil((a-l*D)/U).
                    if any((b-k*D)//U >= -((l*D-a)//U) for k,l in windows):
                        break
                    a,b=a*2,b*2
                else:
                    live|=1<<j
            masks.append(live)
        groups.append(masks)
    nums=[(x&y).bit_count() for x in groups[0] for y in groups[1]]
    check((min(nums),max(nums),sum(nums))==(1,20,10725008))
    print('refinement, cases min max sum', len(nums),min(nums),max(nums),sum(nums))


def rc(s):
    return s[::-1].translate(str.maketrans('01','10'))


def g(s):
    p,h=0,1
    for x in s:
        if x=='0':
            h+=p+p%2
        p=2*p+int(x)
    return h


def opts(r):
    i=r%2
    if r:
        for j in range(2-i):
            yield bin(3*r)[2:]+'0101'+str(1-j),bin(5*r)[2:]+'1001'+str(1-j-i),135*r+14-3*i-6*j
    yield bin(3*r+2)[2:]+'01010',bin(5*r+3)[2:]+'10011',135*r+98-3*i


def witnesses(h):
    # n is the unrestricted middle length. The upper and lower members
    # are tested separately. Enumerate short prefixes and short suffixes
    # of w simultaneously. For each next pair check the product interval.
    hits=set()
    tested=[]
    for n in range(h.bit_length()+1):
        den=135<<(n+10)
        r=isqrt(h//den)
        for a,b,c in opts(r):
            for u in (0,2):
                if (h-c-u)%9:
                    continue
                want=(h-c-u)//9
                ell=len(a)+n+len(b)
                def search(i,j,t):
                    # Fixed leading digits i,j of the word and reverse
                    # complement, including t chosen digits of each side.
                    # Lower estimate uses open remainder intervals conservatively.
                    scale=1<<(n-2*t)
                    if i*j*scale>want+ell+1 or (i+1)*(j+1)*scale<want-ell-1:
                        return
                    if 2*t+1>=n:
                        for mid in ([''] if 2*t==n else ['0','1']):
                            z=bin(i)[2:]+mid+rc(bin(j)[2:])
                            check(len(z)==ell)
                            if abs((want<<ell)-int(z,2)*int(rc(z),2))>((ell+1)<<ell):
                                continue
                            if g(z)==want:
                                hits.add((z,u))
                        return
                    for x in range(2):
                        for y in range(2):
                            search(2*i+x,2*j+y,t+1)
                i,j=int(a,2),int(b,2)
                if i*j*(1<<n)<=want+ell+1 and (i+1)*(j+1)*(1<<n)>=want-ell-1:
                    tested.append(n)
                    search(i,j,0)
    return hits,tested


def run():
    refine()
    # The same bit recurrence must recover both members of actual prime pairs.
    for r,j,w,p in [(1,0,'0000',2758529),(2,0,'0001',9926771),(2,1,'0100',9871289)]:
        a,b,c=list(opts(r))[j]
        for u in (0,2):
            check((a+w+rc(b),u) in witnesses(p+u)[0])
    # Positive controls in both matching branches with odd and empty middles.
    for r in range(4):
        for a,b,c in opts(r):
            for w in ('','1','010'):
                z=a+w+rc(b)
                h=9*g(z)+c
                check((z,0) in witnesses(h)[0])
    for m,top in ((1,6),(7,8)):
        for d in range(1,top+1):
            h=m*((1<<(1<<d))+1)
            hits,tests=witnesses(h)
            check(not hits)
            print('multiplier, index, possible widths, exact hits',m,d,tests,len(hits),flush=True)
    # Exact centered dyadic rail.
    a,b='11100110011','100101000110'
    x=int(a,2)
    check(a.startswith('1110011') and b.startswith('1001010'))
    check(9*x*(int(b,2)+1)==39394125)
    check(9*(g(a)+g(b)-1-x+x%2)+98==-1)
    for n in range(1,90):
        check(9*g(a+'0'*n+rc(b))+98==39394125*(1<<n)-1)
    x=39394125<<8
    check(all((x*x-1)%d for d in range(3,isqrt(x+1)+1,2)))
    print('centered rail through 89 padding bits, primes',x-1,x+1)


if __name__=='__main__':
    run()
