
from math import isqrt, prod
nets = [[7,180],[13,240],[17,270],[19,720],[29,660],[37,210],[41,180],[47,240],[53,270],[59,360],[71,240],[89,240],[101,180],[103,270],[107,150],[109,150],[113,480],[127,180],[137,210],[149,210],[151,570],[157,210],[163,210],[167,270],[191,150],[197,210],[199,630],[211,480],[223,870],[227,330],[229,240],[233,180],[239,270],[257,180],[271,210],[277,180],[281,390],[283,330],[307,390],[317,240],[331,210],[337,180],[347,300],[373,270],[389,180],[397,450],[401,180],[409,150],[431,180],[439,330],[457,450],[461,720],[467,210],[479,210],[487,180],[491,150],[503,240],[509,240],[521,210],[547,480],[557,330]]
L,H=87020,92520
cube_sum=sum(a**3 for a in (19,23,31)); total=73; r=19*23*31
assert 3*L>4*cube_sum+2*32**3+2*total+32+12
assert 3*H<4*cube_sum+12*19**3
assert H<2**17
# log(H)<17*log(2)<17; a very ample scale feasibility margin.
assert 525920>3*(17+900*10+4)

def O(a): return a*(2*a*a+1)//3
for n in (2,3):
    T=n   # t mod 5 equals 2 or 3
    for start in range(5):
        def norm(u):
            B=2*sum(O(c*T) for c in (19,23,31))
            return (r*(n-B-O(u))*pow(4*T,-1,5))%5
        assert any(norm(start+16*T*j) in (1,4) for j in (0,1))

num=den=1
for p,J in nets:
    assert p>5 and all(p%d for d in range(2,isqrt(p)+1))
    assert J<=900 and p<1024
    t=pow(p,1,5); h=[1,2,4,3].index(t)
    # V_j is the normalized mantissa of p^j with residue 1 mod 5.
    # All exponents here are exact; the net has no floating-point input.
    a=1
    values=[]
    for j in range(J+1):
        e=a.bit_length()-1
        e-=(e-h*j)%4
        assert e>=0 and e<=9000
        values.append((a,e))
        a*=p
    # Normalize to a common power-of-two denominator for sorting.
    emax=max(e for a,e in values)
    D=2**emax
    pts=sorted(a<<(emax-e) for a,e in values)+[16*D]
    assert pts[0]==D and pts[-2]<16*D
    assert max(e for _,e in values)<=9000
    for a,b in zip(pts,pts[1:]):
        assert L*b**3<H*a**3
    image={O(a)%p for a in range(p) if (6*a*a+1)%p}
    num*=p-len(image);den*=p
assert len(nets)==61 and len({p for p,_ in nets})==61
assert num*10**29<den
print('61 exact scale nets; remaining fast-branch residue proportion < 10^-29.')
