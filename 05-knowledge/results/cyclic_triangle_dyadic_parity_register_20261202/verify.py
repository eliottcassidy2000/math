def H(m,s):
    M=1<<s
    f=[1]
    for n in range(1,m+1):
        f=[0]+[i*(f[i-1]+(f[i] if i<n else 0))%M for i in range(1,n+1)]
    f.append(0)
    return 3*sum(f[i]**3+f[i]**2*f[i+1]+f[i]*f[i+1]**2 for i in range(1,m+1))%M
def v(n):
    return min(999,(n&-n).bit_length()-1) if n else 999
for s in range(5,17):
    C=[(m,H(m,s)) for m in range(s+(s&1),s+(s&1)+40,2)]
    for m,z in C:
        for n,w in C:
            assert min(s,v(z-w))==min(s,4+v(m-n))

# Match the register to real 3x-1 trajectories at small Fermat indices.
def T(x):
    return (3*x-1)//2 if x&1 else x//2
def word(x,k):
    w=[]
    for i in range(k):
        w.append(x&1); x=T(x)
    return w
for k in range(3,8):
    s=k+4
    regs={H(2*j+2,s):j for j in range(k,k+(1<<(k-1)))}
    assert len(regs)==1<<(k-1)
    for j in range(k,10):
        x=(1<<(1<<j))+1
        for b in [1]*(1<<j)+[0]+[1]*(j+1)+[0]:
            assert x&1==b; x=T(x)
        j0=regs[H(2*j+2,s)]
        u=1
        for i in range(1,k):
            u=(u+(1<<(i+1))*u*u)%(1<<(k+1))
        z=((1+pow(3,j0+1,1<<(k+1))*u)%(1<<(k+1)))//2
        assert word(x,k)==word(z,k)
