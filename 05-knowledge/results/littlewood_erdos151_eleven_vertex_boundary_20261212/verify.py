import ast, base64, gzip, itertools, sys

def unpack(G):
    n=len(G)
    E=[(i,j) for i in range(n) for j in range(i+1,n) if G[i]>>j&1]
    Em=[(1<<i)|(1<<j) for i,j in E]
    T=[(i,j,k) for i,j in E for k in range(j+1,n) if (G[i]&G[j])>>k&1]
    Tm=[(1<<i)|(1<<j)|(1<<k) for i,j,k in T]
    return n,E,Em,T,Tm,{e:i for i,e in enumerate(E)}

def marked(G,z,word):
    n,E,Em,T,Tm,B=unpack(G)
    assert 0<=z<n and word.bit_length()<=len(E)
    bit=lambda i: (word>>i)&1
    for i,j,k in T:
        assert len({bit(B[i,j]),bit(B[i,k]),bit(B[j,k])})==2
    F=1<<z
    non=((1<<n)-1)&~(F|G[z])
    O=[i for i,e in enumerate(Em) if not e&F]
    for i,j in itertools.combinations(O,2):
        U=Em[i]|Em[j]
        if U&non==U and not any(U&t==t for t in Tm):
            assert bit(i)==bit(j)
    for u in itertools.combinations([i for i in range(n) if i!=z],4):
        U=sum(1<<i for i in u)
        a=sorted((G[i]&U).bit_count() for i in u)
        if a in [[0,1,1,2],[1,1,1,1],[1,1,2,2]]:
            assert len({bit(i) for i in O if Em[i]&U==Em[i]})==1

def ordinary(G,k,word):
    n,E,Em,T,Tm,B=unpack(G)
    assert word.bit_length()<=k and word&1
    bit=lambda i: (word>>i)&1
    for i,j,l in T:
        assert len({bit(B[i,j]),bit(B[i,l]),bit(B[j,l])})==2
    idx=len(E)
    rows=[]
    independent=[not any(U&e==e for e in Em) for U in range(1<<n)]
    for U in range(1<<n):
        if independent[U] or any(U&t==t for t in Tm):
            continue
        red=0
        for i in range(n):
            if U>>i&1:
                red|=bit(idx)<<i
                idx+=1
        blue=U^red
        for p,e in enumerate(Em):
            if e&U==e:
                assert (red if bit(p) else blue)&e!=e
        for V,r,b in rows:
            assert not (independent[U&V] and (red&r) and (blue&b))
        rows.append((U,red,blue))
    assert idx==k

def read_models(s):
    for line in s.splitlines():
        t,_,r=line.partition(')')
        G=ast.literal_eval(t+')')
        kind,*fields=r.split()
        if kind=='ordinary':
            kk,_cl,m=fields
            yield G,kind,(int(kk),int(m,16))
        elif kind=='marked':
            z,m=fields
            yield G,kind,(int(z),int(m,16))
        else:
            raise ValueError(kind)

def main():
    g=base64.b85decode(b''.join(open(sys.argv[1],'rb').read().split()))
    D={}
    for G,kind,params in read_models(gzip.decompress(g).decode()):
        assert G not in D
        D[G]=kind
        (ordinary if kind=='ordinary' else marked)(G,*params)
    assert len(D)==940 and list(D.values()).count('marked')==374
    print('verified',len(D),'distinct models')
    if len(sys.argv)>2:
        L=open(sys.argv[2]).read().splitlines()
        E={tuple(map(int,row.partition(':')[2].split())) for row in L if row.startswith('bad 11:')}
        assert E==D.keys()
        assert '11 generated 276701302 old 2894632 labeled selector fails 2073 labeled after joins 2004 unique selector fails 999 unique after joins 940' in L
        print('all models match the canonical exception census')

if __name__=='__main__':
    main()
