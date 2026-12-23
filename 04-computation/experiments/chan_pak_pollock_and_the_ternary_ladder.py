"""Check short even transitions, five solid laws and exact ladder witnesses."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import isqrt


def check(test):
    if not test:
        raise ArithmeticError("ladder check failed")


def binary(n):
    return bin(n)[2:]


def reverse(w):
    return ''.join(str(1-int(x)) for x in w[::-1])


def parent(word):
    p,h = 0,1
    for x in word:
        if x=='0':
            h += p+(p&1)
        p = 2*p+int(x)
    return h


def directed_paths(parts):
    # Each block may supply sites before and after the apex. Each side
    # visits its nonempty blocks in increasing order. All triangle arcs
    # are cyclic. The apex wins the first int(label,2) sites in each block.
    states=Counter({(True,False):1})
    for label in parts:
        size=1 if len(label)==1 else 3
        wins=int(label,2)
        nxt=Counter()
        for order in permutations(range(size)):
            for cut in range(size+1):
                left,right=order[:cut],order[cut:]
                if not all((y-x)%3==1 for u in (left,right)
                           for x,y in zip(u,u[1:])):
                    continue
                for (can_enter,started),weight in states.items():
                    if right and not started and right[0]>=wins:
                        continue
                    key=(left[-1]>=wins if left else can_enter,
                         started or bool(right))
                    nxt[key]+=weight
        states=nxt
    return states[(True,True)]+states[(True,False)]


def chart(a,word,offset):
    if offset:
        r=2*a
        p,q=3*r+2,5*r+3
        middle='0'+word+'0'
        c=135*r+98
    else:
        r=3*a+1
        p,q=3*r,5*r
        middle='1'+word+str(r%2)
        c=135*r+14-3*(r%2)
    x,y=binary(p),binary(q)
    b=x+'0101'+middle+reverse(y+'1001')
    low=list(x)+['01','01']+list(middle+reverse(y+'1001'))
    high=list(y)+['10','01']+list(reverse(x+'0101'+middle))
    h=parent(b)
    check(directed_paths(list(b))==h)
    check(directed_paths(low)==9*h+c)
    check(directed_paths(high)==9*h+c+2)
    return h,9*h+c


def phase():
    intervals=[(107,127),(742,755)]
    possible=[]
    for j in range(6):
        for u,(l,h) in enumerate(intervals):
            for v,(ll,hh) in enumerate(intervals):
                for z in range(-40,41):
                    if 3*l-2**j*hh<=1000*z<=3*h-2**j*ll:
                        possible.append((2*j,u,v,z))
    check(possible==[(2,1,0,2)])
    print('width change, old branch, new branch, integer shift',possible)
    for a in range(100):
        A,B=192*a+74,320*a+115
        Ap,Bp=288*a+106,480*a+178
        check(9*A*B-4*(Ap+1)*(Bp+1)==192*a-22)
    check((Fraction(10,96)+Fraction(18,160))/2-Fraction(1,48)**2/8
          -Fraction(17,15360)>Fraction(107,1000))
    check(Fraction(1,8)+Fraction(44,30720)<Fraction(127,1000))
    check((Fraction(74,96)+Fraction(115,160))/2-Fraction(1,16)**2/(8*Fraction(7,10))
          -Fraction(15,15360)/Fraction(7,10)>Fraction(742,1000))
    check((Fraction(75,96)+Fraction(116,160))/2+Fraction(27,30720)/Fraction(7,10)
          <Fraction(755,1000))


def F(a):
    return 45*a*(3*a+1)//2-1


def solids():
    def values(x):
        return ((x**3-x)//6,(2*x**3+x)//3,x**3,
                x*(5*x*x-5*x+2)//2,x*(3*x-1)*(3*x-2)//2)
    for a in range(501):
        tri,octa,cube,ico,dod=[v-u for u,v in zip(values(a),values(a+1))]
        t=a*(a+1)//2
        check((tri,octa,cube)==(t,4*t+1,6*t+1))
        check(F(a)==5*dod-6==9*ico-10==135*t-45*a-1)
        check(F(3*a+1)==9*F(a)+270*a+98)
    print('solid forward differences for a=0 through 500 pass')
    for p in (3,5,17,257,65537):
        counts=Counter()
        a=3
        for _ in range(p-1):
            counts[F(a)%p]+=1
            a=(3*a+1)%p
        check(len(counts)==(1 if p<17 else (p+1)//2))
        if p>=17:
            check(a==3 and set(counts.values())=={1,2})
            check(sum(n==1 for n in counts.values())==2)
        print('Fermat modulus, image size',p,len(counts))


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def examples():
    examples=[
        (3,'0010010111','000001000110',2,2),
        (10,'001101011101','11010001100010',2,0),
        (31,'0111101','111101011',2,0),
        (94,'000010011000111','11001100011100111',0,2)]
    for a,old,new,d,e in examples:
        x,h=chart(a,old,True)
        y,k=chart(a,new,False)
        check(len(new)==len(old)+2 and h+d==y)
        check(y-F(3*a+1)==9*(x-F(a))+d)
        z=k+e
        if a in (3,31):
            check(prime(z))
        elif a==94:
            check(z%7==0 and prime(z//7))
        print('a, first parent, shared count, final count',a,x,y,z)
    # A separate main-to-main transition has width change five.
    p=parent(binary(6)+'01010'+'001111'+'1'+reverse(binary(10)+'1001'))
    q=parent(binary(3)+'01011'+'10000000100'+'1'+reverse(binary(5)+'1001'))
    check(9*p+278==q)
    print('odd jump control',p,q)


if __name__=='__main__':
    phase()
    solids()
    examples()
