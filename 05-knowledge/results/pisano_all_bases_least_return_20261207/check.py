from math import gcd

def orbit(m):
    a,b,start = 0,1%m,1%m
    out = []
    while True:
        out.append(a)
        a,b = b,(a+b)%m
        if (a,b)==(0,start):
            return out

for m in range(1,6001):
    p=len(orbit(m))
    core=m
    while core%5==0:
        core//=5
    first=core==2 and m>2
    second=(core==1 and m>1) or core==6
    if ((p==6*m)!=first or (p==4*m)!=second
        or (p>4*m and not first)):
        raise ValueError((m,p))

checks=0
for b in range(2,41):
    m=b
    while m<=30000:
        f=orbit(m)
        d=[x//(m//b) for x in f]
        P=len(f)
        for t in range(1,P):
            if P%t==0 and all(x==d[(i+t)%P] for i,x in enumerate(d)):
                raise ValueError((b,m,t))
        checks+=1
        m*=b
if checks!=142:
    raise ValueError(checks)

F=[0,1]
for _ in range(200):
    F.append(sum(F[-2:]))
for t in range(1,201):
    observed=gcd(F[t+1]-1,F[t],F[t-1]-1)
    r=t//2
    expected=(2 if t%3==0 else 1) if t%2 else (
        F[r] if r%2==0 else F[r-1]+F[r+1])
    if observed!=expected:
        raise ValueError((t,observed,expected))
print("6000 modulus tests, 142 digit tests, 200 inverse formula tests")
