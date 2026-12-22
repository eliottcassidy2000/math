# Critical first-drop fibers: first triple at 62 odd steps
2026-12-22. Exact finite threshold and an infinite suffix lift; no claim of universal Collatz descent.

Continuation of [first double at 22](https://github.com/eliottcassidy2000/math/commit/72f98eae70fb6f1900d36f8b298d065825d3585e). Fermat's ascending-pair branch budget and Parmenides's first-drop directed-rank obstruction inspired moving the check from independently enumerated words to one shared physical starting-coordinate cylinder. Three earlier archive mechanisms:
* [March depth-width-carry constraints](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): distinguish the depth and multiplicity registers in a weighted board; only transfer the separation, not its tournament claims.
* [July support-triple residue law, exact intersection sweep](https://github.com/eliottcassidy2000/math/commit/64337c194b3ad7912d9b337941201febe2e15e0e): one common intersection of three marked boundary windows, rather than three marginal counts.
* [September FLP shadow-error adaptive shift](https://github.com/eliottcassidy2000/math/commit/17f39b8eb55833276d1c733d4e8462cb802fc338): preserve the integer coordinate and its affine correction when shifting the address.

## 1. Stronger width fence

For three distinct critical ballot words with common endpoint and h odds, let their positive starts be x, x+d, x+e, 0<d<e. All starts are congruent to 3 mod4 and all carries are congruent mod4. Therefore d,e are positive multiples of4. For length >5, all three starts must satisfy the first five strict slope tests. Exact residue check modulo32 gives precisely {7,15,27,31}. No three of these on the periodic circle have span 8 (equivalently no x,x+4,x+8). Thus a triple needs e>=12. Four starts require e>=16, since two consecutive gaps of4 are forbidden. The carry width from the preceding note must be >=e*3^h. The exact bound excludes all triples through h=53 and all quadruples through h=62. For h=54,...,62, max possible e is 12, so only d=4 or8 need be checked.

## 2. Synchronized three-carry search

Let M=3^h, L=ceil(h log_2 3), A_j=floor(j log_2 3) via integer comparisons, W_j=3^(h-1-j), S_j=sum_{k>=j}W_k*2^A_k. Read the unknown x in ordinary binary, least significant digit first. After t digits let x=r+2^t q, with r the named residue. For the three starts x+d_i, d_i=(0,d,e), the actual current states have exact form 3^a_i q+b_i. Start with a_i=0, b_i=d_i, B_i=0 (partial full-depth carry). Choose the next digit bit in {0,1}, writing q=2q'+bit, and compute v_i=3^a_i bit+b_i. Its parity epsilon_i=v_i mod2 determines
    a_i' = a_i+epsilon_i
    b_i' = (3^epsilon_i*v_i+epsilon_i)/2
    B_i' = B_i+epsilon_i W_(a_i)2^t.
Thus one binary branching choice advances all physical arms. Reject if a_i'>h, if too few positions remain, or if a proper prefix fails 3^a_i'>2^(t+1).

At depth t all remaining odd positions for arm i are at least t and at most A_j for their rank j. Its possible complete carry lies in
    [B_i+2^t(3^(h-a_i)-2^(h-a_i)), B_i+S_(a_i)].
If t>A_(a_i) for an unfinished arm it is impossible. The lower bound places remaining odds consecutively; the upper places every remaining odd at the latest allowed position. Actual common endpoint requires the adjusted carries B_i(final)+d_i*M to be equal. Intersect all three shifted intervals and reject if empty. These are necessary pruning tests, and no legal triple is lost. At L check all a_i=h and all b_i equal. This is sufficient for equal endpoint, with all proper-prefix slope tests already checked. The final slope is <1; every such word triple gives actual first drops at all sufficiently large positive lifts of r modulo 2^L.

## 3. Exact threshold and witness

Node counts for the two displacement patterns combined, after analytic exclusion of smaller h:
    h       54  55  56  57  58   59   60   61   62
    nodes   11  14  17  20  54  101  253 1798 7688
    fibers   0   0   0   0   0    0    0    0   18
All eighteen triple fibers at 62 have gaps d=4,e=12; none have d=8,e=12. Quadruple fibers excluded by the width fence, so these eighteen are actual distinct fibers, not merely subtriples. One witness:
    x=357452472508127658051480314011
    x+4=357452472508127658051480314015
    x+12=357452472508127658051480314023
    endpoint=215162473030157478869843395088
All three first drop at step 99, with 62 odds, independently evaluated by integer shortcut iteration. The words:
    110111101001101101101101101100110110101110101110011101010110110110101101101011011010110110110101100
    111110111110010110110110110111011100001110001110011101010110110110101101101011011010110110110101100
    111011011111110101101110111100110111111111011111001111011110001001111100011110001101000010101000000

The first triple at h=62 persists at every h>=62: delete the common final even, append an odd then the even count required at the next critical length. The carry differences all multiply by3, d_i stay fixed. This is precisely the suffix lift for the double family, now with three arms. The enormous numerical starts are not a search cutoff but particular representatives of full residue rays. Scope excludes rescued slope-violating first-drop words at small heights.

## Reproduction (Python integers)

```python
def cap(j):
    i=0
    while 2**(i+1)<3**j: i+=1
    return i

def scan(h,d,e):
    M=3**h; L=0
    while 2**L<M: L+=1
    D=(0,d,e); A=[cap(j) for j in range(h)]
    W=[3**(h-j-1) for j in range(h)]
    S=[0]*(h+1)
    for j in range(h-1,-1,-1): S[j]=S[j+1]+W[j]*2**A[j]
    nodes=hits=0; samples=[]
    def dfs(t,a,B,b,r):
        nonlocal nodes,hits
        nodes+=1
        lows=[]; highs=[]
        for i in range(3):
            j=a[i]
            if j<h and t>A[j]: return
            lows.append(B[i]+2**t*(3**(h-j)-2**(h-j))+D[i]*M)
            highs.append(B[i]+S[j]+D[i]*M)
        if max(lows)>min(highs): return
        if t==L:
            if a==[h]*3 and len(set(b))==1:
                hits+=1
                samples.append((r,b[0]))
            return
        for bit in range(2):
            aa=[]; BB=[]; bb=[]
            for i in range(3):
                v=b[i]+bit*3**a[i]; eps=v%2; j=a[i]+eps
                if j>h or j+L-t-1<h or (t+1<L and 2**(t+1)>=3**j):break
                aa.append(j)
                BB.append(B[i]+(W[a[i]]*2**t if eps else 0))
                bb.append((3**eps*v+eps)//2)
            else: dfs(t+1,aa,BB,bb,r+bit*2**t)
    dfs(0,[0]*3,[0]*3,list(D),0)
    return nodes,hits,samples

for h in range(2,63):
    span=sum(3**(h-j-1)*2**cap(j) for j in range(h))-(3**h-2**h)
    if h<54: assert span<12*3**h
    else:
        assert 12*3**h<=span<16*3**h
        print(h, scan(h,4,12)[:2],scan(h,8,12)[:2])
```

The next natural task is the first quadruple fiber. It needs the four-arm analogue with minimum displacement span sixteen, not a full enumeration of parity words. The same method applies to any fixed number of simultaneous arms or physical spacing profile.
