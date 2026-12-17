# One 111 window is enough for all four sharp 12/13 joins at depth 64

**PROVED on the named branch-12 families.** The [strict depth-64 veto](https://github.com/eliottcassidy2000/math/blob/a5b5ebf6461d696fcdd10060a441c3e98286d7ba/research/collatz-branch12-depth64-dyadic-register-and-sharp-71-double-chord-joins.md) rules out a 12/13 pair of square chords if no three consecutive odd steps are allowed. Relax just that condition to **at most one occurrence of 111** (counting sliding windows); keep **no descent below the seed through step 64**. The [independent one-triple construction](https://github.com/eliottcassidy2000/math/blob/840841155de7e0355bb16ecfcd51c1b27b73e3c4/research/collatz-landing12-13-one-triple-sharp-and-dyadic-register.md) also gives existence at arbitrarily prescribed finite depth. Here is the full depth-64 count and an explicit simultaneous certificate for all four cylinders:

- Exactly **46,035** depth-64 parity words are realized by actual positive integer seeds with the two square chords in the marked branch.
- **Every one** of those words works with **every one** of the four [length-75 shared-join cylinders](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md). The sharp inverse-length cap inside the relaxed corridor is therefore still **75**, with rival lengths (75,70).
- A common seed residue for all four is `312467380167990267 mod 2^64`, which has its sole 111 at steps 15–17. The square chords and ordinary fresh smaller rivals are realized at the **same integer seed** in each compatible family. Neither rival is claimed square.

The [same-address ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) separates integer seeds from matching table addresses. Here the proved local isometries let us hold the dyadic portrait while varying the ternary join address on one **integral** ray.

## The dyadic register on the marked 12/13 ray

Use the published representative of X²−23765110Y²=−669167250 tagged (1002,2047) mod 4096, with Y negated, original exponent e=1068348, and seed x=(4096X²−13349·27875²)/(10657·27875²). Write U for the fundamental positive norm-one unit and shorten the stride to R=44006798478792656250. This is the odd part of the original marked period times two. The replay checks that R is still a multiple of every odd-place period in the original marks, so integrality, chord divisibility, and the required ternary base class are preserved.

For G=U^R, its coefficients satisfy v₂(G_im)=2 and G_re≡1 mod16. For G^h, h≠0, the imaginary valuation is k=2+v₂(h), by the doubling and odd-power formulas. The real coefficient differs from 1 at valuation 2k because D has valuation one and the real coefficient plus 1 has valuation one. On the starting marked point, v₂(X)=1 and Y is odd, and these valuations are invariant under G. Therefore

`v₂(X_{j+h}−X_j)=1+k,qquad v₂(X_{j+h}+X_j)=2.`

The seed formula contributes another 12, yielding

`v₂(x_{j+h}−x_j)=17+v₂(h).`

The starting seed is 89083 mod 2^17, so the ray visits **every** lift of that class, exactly once per 2^q index values at depth 17+q. In particular the positive root need not run freely even when its square fills this shifted seed disk.

## Exact word count and simultaneous lifts

On the marked branch x≡7163 mod8192, the landing-12 square requires (10657x+13349)/4096 to be an even square. Reducing modulo 32 gives x≡7163, 72699 or 89083 mod 2^17. The first two are below the seed at step 15, since that iterate is (19683x+44143)/32768 and their positive seeds are at least 7163. The last one fixes the 17-step prefix `11011011010110111` and has positive ascent at each prefix. (The global norm screen also leaves only the last class, but is not needed for this count.)

Every parity word of length 64 corresponds to one seed residue modulo 2^64. For a prefix of length i and o odd steps, its iterate is (3^o x+C)/2^i, C≥0. The carry bound below shows that the first prefix with 3^o<2^i really drops below x in the marked range. Thus count continuations by retaining the last two bits, forbidding another 111, and requiring positive prefix slope.

For the chosen common word the dyadic exponent index is `j≡100457569689358 mod 2^47`. The [exact ternary isometry](https://github.com/eliottcassidy2000/math/blob/4ef9aff4d40a20f854f57912223495b5f86aa96d/research/collatz-branch12-double-square-chords-exact-ternary-register.md) gives v₃(x_j−x_i)=14+v₃(j−i) here since v₃(R)=12. Thus each of the four join addresses modulo 3^26 imposes exactly one j class modulo 3^26. CRT combines it with any of the dyadic classes, with no independence assumption on Pell points. Adding multiples of 2^47·3^26 keeps both, preserves the odd-place marks, and yields arbitrarily large positive seeds. The published lower bound of 75 on the larger coarse branch also applies on this subfamily.

### Why the slope test is exact here

At the first down-slope prefix, write y=x_i and use the affine error recurrence `C/3^o = Σ_{j odd step} 2^(j−1)/3^{o_j}`, where o_j is the odd count through step j. Before the first slope crossing, each summand is at most 1/2 because j is still on the nondecreasing-slope side (a crossing can occur only at an even step). Hence C≤32·3^o at depth ≤64. For a down-slope prefix the magnitude of 2^i−3^o is nonzero. The finite table of i≤64 and o≤i gives `32·3^o/(2^i−3^o) < 10000` for all down-slope cases. All marked seeds have x≥x0>10,000 or, more generally, the original corridor cutoff x≥27584393904123, so the first down-slope prefix is a genuine drop. Equality of slopes is impossible after a nonempty prefix. The same proof ensures every word counted by the recursion stays above its seed.

## Replay

```python
assert all(32*3**o < 10000*(2**i-3**o)
           for i in range(1,65) for o in range(i+1) if 3**o<2**i)
from functools import lru_cache
from sympy.solvers.diophantine.diophantine import diop_DN

D,N,A,a,b,s=23765110,-669167250,27875,10657,13349,5
U=tuple(map(int,diop_DN(D,1)[0]))
X,Y=next((int(x),-int(y)) for x,y in diop_DN(D,N) if (x%4096,y%4096)==(1002,2047))
e,R=1068348,44006798478792656250
x0=1019+512*3**14*12
SD=8192*3**14
assert X*X-D*Y*Y==N and U[0]*U[0]-D*U[1]*U[1]==1
def mul(z,w,P):
    x,y=z;u,v=w
    return (x*u+D*y*v)%P,(x*v+y*u)%P
def power(z,k,P):
    w=(1,0)
    while k:
        if k&1:w=mul(w,z,P)
        z=mul(z,z,P);k//=2
    return w
for p,o in [(3**14,1062882),(5**7,156250),(223**2,99458),(10657,10657)]:
    assert R%o==0 and power(U,R,p)==(1,0)
assert tuple(z%32 for z in power(U,R,32))==(17,4)
def seed(j,P):
    M=P*a*A*A*s
    u,v=mul((X,Y),power(U,e+R*j,M),M)
    assert u%A==0 and v%s==0 and (4096*u*u-b*A*A)%(a*A*A)==0
    return (4096*u*u-b*A*A)//(a*A*A)%P
assert seed(0,SD)==x0%SD
assert seed(0,2**17)==89083

@lru_cache(None)
def count(i,o,last,left):
    if i==64:return 1
    v=0
    for bit in (0,1):
        extra=(last=='11' and bit==1)
        if left>=extra and 3**(o+bit)>2**(i+1):
            v+=count(i+1,o+bit,(last+str(bit))[-2:],left-extra)
    return v
prefix='11011011010110111'
assert count(17,prefix.count('1'),'11',0)==46035
word=prefix
while len(word)<64:
    for t in '01':
        if word.endswith('11') and t=='1':continue
        w=word+t
        if 3**w.count('1')>2**len(w) and count(len(w),w.count('1'),w[-2:],0):
            word=w;break
def parity(x,l):
    W=''
    for _ in range(l):
        t=x%2;W+=str(t);x=(3*x+1)//2 if t else x//2
    return W
r=0
for i,t in enumerate(word):
    if parity(r,i+1)[-1]!=t:r+=2**i
assert parity(r,64)==word
jd=0
for i in range(47):
    if seed(jd,2**(18+i))!=r%2**(18+i):jd+=2**i
assert seed(jd,2**64)==r
print('word,seed,jd',word,r,jd,flush=True)
V=[486557943308,1525968851543,1533077019260,2223648235511]
for v in V:
    want=(x0+SD*v)
    assert want%3**14==x0%3**14
    jt=0
    for i in range(26):
        P=3**(15+i)
        for d in range(3):
            if seed(jt+d*3**i,P)==want%P:
                jt+=d*3**i;break
        else:raise AssertionError('ternary digit')
    j=jd+2**47*((jt-jd)*pow(2**47,-1,3**26)%3**26)
    assert seed(j,2**64)==r and seed(j,3**40)==want%3**40
    print(v,j,e+R*j,flush=True)

words=[[12,"1525968851543","2541865828329",75,70,"000000101110010101011101100100110111110011011011110001110111101111111111111","0000100011110100100110111101000011111010101011111111111111001101111111"],[12,"2223648235511","2541865828329",75,70,"000000101110010101011101100100110111110011011011110111110110110110111111111","0000100011110100100110111101000011111010101011111111010111111111110111"],[12,"486557943308","2541865828329",75,70,"001001000110101001101101010101011001110110111101111000111011110111111111111","0000100011110100100110111101000011111010101011111111111111100110111111"],[12,"1533077019260","2541865828329",75,70,"001001000110101001101101010101011001110110111101111011111011011011011111111","0000100011110100100110111101000011111010101011111111101011111111111011"]]
for _,v,M,_,_,w,t in words:
    V=int(v); M=int(M)
    for z in [V,V+M]:
        n=x0+SD*z; H=[n]
        for i in range(13):
            y=H[-1]; H.append((3*y+1)//2 if y%2 else y//2)
        for j,w0 in [(12,w),(13,t)]:
            y=H[j]
            for i,d in enumerate(w0):
                if d=='1':
                    assert y%3==2
                    y=(2*y-1)//3
                else: y*=2
                if i==0:assert y!=H[j-1]
            assert 0<y<n and 2**len(w0)<3**w0.count('1')

```

## None of the twelve named cutoff rivals is a square

This obstruction applies to the two length-71 cylinders of 5/13 as well as the four length-75 cylinders of 12/13. An inverse word of length L with h odd inverses maps its landing y to (2^L y−C)/3^h. For L≥5 the residue modulo 32 is independent of y. Starting with C=0, Q=1, every letter doubles C, and an odd letter then adds Q and replaces Q by 3Q. The endpoint is −C/Q mod32. For the six named rows, the first rival is always 31 mod32; the landing-13 rival is 31, 15, 31, 7, 31, or 27 respectively. These are all odd nonsquares even mod8. This does not exclude different square-source words on the same cylinder. Equivalently, the last three letters of an odd square-source word must be OEO: of EEO, EOO, OEO, OOO only OEO gives an odd square residue mod8. Every named tape here fails that cheap terminal test.

```js
const rows=[[5,"693064755647","00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],[5,"7208444259323","00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"],[12,"1525968851543","000000101110010101011101100100110111110011011011110001110111101111111111111","0000100011110100100110111101000011111010101011111111111111001101111111"],[12,"2223648235511","000000101110010101011101100100110111110011011011110111110110110110111111111","0000100011110100100110111101000011111010101011111111010111111111110111"],[12,"486557943308","001001000110101001101101010101011001110110111101111000111011110111111111111","0000100011110100100110111101000011111010101011111111111111100110111111"],[12,"1533077019260","001001000110101001101101010101011001110110111101111011111011011011011111111","0000100011110100100110111101000011111010101011111111101011111111111011"]];
function residue(T){
 let C=0,Q=1;for(const d of T){C=2*C%32;if(d==='1'){C=(C+Q)%32;Q=3*Q%32;}}
 let i=1;while(i*Q%32!==1)i++;
 return (32-C*i%32)%32;
}
const got=rows.map(([i,r,w,t])=>[i,r,residue(w),residue(t)]);
if(JSON.stringify(got)!=='[[5,"693064755647",31,31],[5,"7208444259323",31,15],[12,"1525968851543",31,31],[12,"2223648235511",31,7],[12,"486557943308",31,31],[12,"1533077019260",31,27]]')throw Error("endpoint");
```
