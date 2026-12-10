"""Prime q replay for the alternate-prime type-II certificate."""
from check import per, require


def compressed(q):
    ell=(q+1)//2
    sq={x*x%q for x in range(1,q)}
    d=next(x for x in range(1,q) if x not in sq)
    def chi(x):
        return 0 if x%q==0 else (1 if x%q in sq else -1)
    # Square a non-scalar norm-one element to get order ell.
    a,b=next((a,b) for b in range(1,q) for a in range(q)
             if (a*a-d*b*b)%q==1 and a*b%q!=0)
    a,b=(a*a+d*b*b)%q, 2*a*b%q
    def act(v): return ((a*v[0]+d*b*v[1])%q,(b*v[0]+a*v[1])%q)
    def label(v): return q if v[0]==0 else v[1]*pow(v[0],-1,q)%q
    def orbit(v):
        z=[v]
        for _ in range(ell-1):
            z.append(act(z[-1]))
        require(act(z[-1])==v and len({label(w) for w in z})==ell,'free orbit')
        return z
    os=[orbit((0,1))]
    used={label(w) for w in os[0]}
    os.append(orbit((1,next(t for t in range(q) if t not in used))))
    require(len({label(w) for o in os for w in o})==q+1,'orbit cover')
    def entry(v,w):return chi(v[0]*w[1]-v[1]*w[0])
    m=[[sum(entry(o[0],w) for w in t) for t in os] for o in os]
    require(m[0][1]==m[1][0],'symmetric quotient')
    require(all(sum(m[i][k]*m[k][j] for k in range(2))==q*(i==j)
                for i in range(2) for j in range(2)),'conference quotient')
    a,b=m[0]
    d=m[1][1]
    h=((1,1),(1,-1))
    k=((1,-1),(-1,-1))
    w=[[m[i//2][j//2]*h[i%2][j%2]+(i//2==j//2)*k[i%2][j%2]
        for j in range(4)] for i in range(4)]
    if b%ell:
        require((a+d)%ell==0,'opposite diagonal')
        require((per(w)-8*(3-(b*b-1)**2)) % ell == 0,
                'formula: 8*(3-(b*b-1)**2)')
    else:
        require((per(w)-16*a*d)%ell==0,'zero cross-block formula')
    return ell,m,per(w)%ell


if __name__=='__main__':
    for q in (5,13,37,61,73,157):
        ell,m,res=compressed(q)
        nonres=(pow(3,(ell-1)//2,ell)==ell-1)
        if nonres: require(res!=0,'alternate-prime certificate')
        print(q,ell,m,res,nonres)
