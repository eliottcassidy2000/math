"""Riemann--Roch test at the two conjugate points of the degree-eleven unit-gap curve."""
def times(a, b):
    # F4 = {0,1,w,w+1} with w^2=w+1, encoded by the integers 0,1,2,3.
    if min(a,b)<2:
        return a*b
    return 1 if a!=b else a^1


def product(a,b,length):
    out = [0]*length
    for i,x in enumerate(a[:length]):
        for j,y in enumerate(b[:length-i]):
            out[i+j] ^= times(x,y)
    return out


def power(a,k,length):
    value = [1]+[0]*(length-1)
    while k:
        if k & 1:
            value = product(value,a,length)
        a = product(a,a,length)
        k >>= 1
    return value


def series(length):
    t = [2,1]+[0]*(length-2)
    t1 = [t[0]^1]+t[1:]
    rhs = product(t,product(t1,t1,length),length)
    w, inv = [2]+[0]*(length-1), [0]*length
    for i in range(length):
        if i:
            candidates = [c for c in range(4) if power(w[:i]+[c],11,i+1)[i]==rhs[i]]
            assert len(candidates)==1
            w[i], = candidates
        candidates = [c for c in range(4) if product(t1,inv[:i]+[c],i+1)[i]==int(i==0)]
        assert len(candidates)==1
        inv[i], = candidates
    return t,w,inv


def vanishing_test(n, cusp):
    # Poles at infinity <=2n+cusp, zeros of order >=cusp at the ramified origin.
    t,w,inv = series(n)
    basis,relations = {},[]
    columns = []
    for j in range(11):
        ell = (2*j)//11
        low = -((j-cusp)//11)
        high = (2*n+cusp-3*j+11*ell)//11
        for i in range(low, high+1):
            assert i>=0
            jet = product(product(power(t,i,n),power(w,j,n),n),power(inv,ell,n),n)
            mask = sum(x << (2*k) for k,x in enumerate(jet))
            vector = 1 << len(columns)
            columns.append((i,j,ell))
            while mask and mask.bit_length() in basis:
                old, coeff = basis[mask.bit_length()]
                mask ^= old
                vector ^= coeff
            if mask:
                basis[mask.bit_length()] = mask,vector
            else:
                relations.append([col for k,col in enumerate(columns) if vector >> k & 1])
    return len(basis),relations


if __name__=='__main__':
    assert vanishing_test(11,0) == (18,[])
    assert vanishing_test(3,7) == (2,[[(1,0,0),(0,7,1),(0,8,1)]])
    print('11D: eighteen independent binary columns')
    print('3D+7C: unique function T + (w^7+w^8)/(T+1)')
