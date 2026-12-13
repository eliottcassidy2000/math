# Odd paired-tower spectra recover the even spectral chart, not paths

Start with the [paired regular tower](https://github.com/eliottcassidy2000/math/blob/3beb0f258616a31e2c22c8c6d726a58f5daa4100/research/paired_cyclic_regular_towers_recover_countable_tournaments_20261212.md). A base skew tournament matrix A of order m is doubled into complementary pairs; the odd board adds one apex and the even board here is its apex deletion. These are two charts of the same paired board, not two consecutive odd-tower prefixes.

Write Q(z)=det(zI−A), R(z)=1ᵀ adj(zI−A) 1, and z=(λ+λ⁻¹)/2. Let E and O be the even and odd skew characteristic polynomials. Then
```
E(λ) = (2λ)^m Q(z)
O(λ) = λ (2λ)^m [Q(z) + λ⁻¹ R(z)].
```
The first is the Schur complement of the pair-sum block λI; the second includes the apex, giving λ det((λ²+1)I−2λ A+2J), with J=11ᵀ. The rank-one determinant formula gives the displayed expression without any invertibility assumption after clearing denominators.

Put F(λ)=O(λ)/[λ(2λ)^m]. Reading the *same* polynomial at reciprocal arguments separates the two charts:
```
R(z) = [F(1/λ)−F(λ)]/(λ−λ⁻¹)
Q(z) = [λ F(λ)−λ⁻¹ F(1/λ)]/(λ−λ⁻¹).
```
Thus two odd lifts are cospectral exactly when their bases have the same Q and R. The odd spectrum determines the even spectrum and the spectral moments 1ᵀA^j1. Even cospectrality alone only determines Q: the transitive triple and directed triangle share Q=z³+3z but have R=3z²+1 and R=3z²+9 respectively. This is the exact extra coordinate of the apex.

## The extra coordinate does not recover Hamilton paths

Encode A by a mask on pairs (i,j), i<j, in lexicographic order from least significant bit, with bit one for i→j. Six-vertex masks 89 and 145 have no source or sink, so the apex is intrinsic by the original paired-tower lemma. They have identical
```
Q(z)=z⁶+15z⁴+47z²+1
R(z)=6z⁵+68z³+118z.
```
Their base path counts are 25 vs 33. Their even and odd lifts are respectively cospectral, but the odd lifts have **3,669,767 vs 3,670,615** Hamilton paths. So the odd spectrum does repair the missing even spectral chart automatically, but neither spectrum alone nor both together are a complete invariant for a Chan–Pak move. The remaining distinction is in vertex-simple traversals, not the total rooted walk moments.

## Small exact replay (Python)

```python
def base(mask,m=6):
    A=[[0]*m for _ in range(m)]
    k=0
    for i in range(m):
        for j in range(i+1,m):
            A[i][j]=2*((mask>>k)&1)-1
            A[j][i]=-A[i][j]
            k+=1
    return A

def mm(A,B):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]

def readings(A):
    m=len(A)
    P=[[int(i==j) for j in range(m)] for i in range(m)]
    s=[]
    for j in range(1,m+1):
        P=mm(P,A)
        if j%2==0:
            s.append((sum(P[i][i] for i in range(m)),sum(map(sum,P))))
    return s

def lift(A):
    m=len(A)
    B=[[0]*(2*m+1) for _ in range(2*m+1)]
    def arc(i,j,s):
        B[i][j],B[j][i]=s,-s
    for i in range(m):
        x,y=2*i+1,2*i+2
        arc(0,x,1); arc(0,y,-1); arc(x,y,1)
        for j in range(i+1,m):
            for a in (0,1):
                for b in (0,1):
                    arc(x+a,2*j+1+b,A[i][j]*(1 if a==b else -1))
    return B

def paths(A):
    m=len(A)
    D=[[0]*m for _ in range(1<<m)]
    for i in range(m):
        D[1<<i][i]=1
    for S in range(1,1<<m):
        for i,t in enumerate(D[S]):
            if t:
                for j,e in enumerate(A[i]):
                    if e>0 and not (S>>j)&1:
                        D[S|(1<<j)][j]+=t
    return sum(D[-1])

for mask,h,H in [(89,25,3669767),(145,33,3670615)]:
    A=base(mask)
    assert all(abs(sum(r))<5 for r in A)
    assert readings(A)==[(-30,-22),(262,166),(-2526,-1462)]
    assert paths(A)==h and paths(lift(A))==H
```
The traces determine Q by Newton's identities. The sums of entries of A^j give the Laurent expansion of R/Q at infinity, whose first m coefficients determine R.
