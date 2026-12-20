# The even-intersection branch reduces to twelve unique lifts

[Gauss's full catalog search](https://github.com/eliottcassidy2000/math/blob/134a1d99fad558d0c9670a22b6f23b9744a8b8fc/research/gauss-elliptic-five-erasures-exact-twenty-seven-lanes.md) closes the overall five-erasure minimum at **27**. Independently, the *even-intersection* portion of the 26-lane lower bound admits a much smaller proof: the [two allowed quadratic types](https://github.com/eliottcassidy2000/math/blob/63ded7a836e0ae0efd283999c4fe4e4d01bcf065/research/euler-elliptic-five-erasure-26-even-overlap-gram-extension.md) reduce the 918 residuals to twelve, and each has only one possible full lift up to permuting the eight inside sites. None of those twelve lifts has even one eligible unpinned named row. This does not independently exclude odd intersections.

## Why the full lift is unique

Pin a weight-eight row R in an all-eight bank having only even row intersections. The full code is doubly even and self-orthogonal. Its projection outside R is an even length-18 code D of dimension eight and minimum distance six; minimum seven at these parameters is impossible by the optimal-code classification. Inside, parity is even. Write E8 for the even-weight binary space on eight sites. The inside class of any lift is well defined in V=E8/<1>, a nondegenerate dimension-six quadratic space with q=weight/2 mod 2. Doubly even full weight means that the linear map D→V preserves q (hence the polar form). At type (2,144), the outside polar rank is six, so this map is surjective with kernel exactly the radical. Its quotient is a plus-type isometry D/rad→V.

Any two isometries differ by an element of O(V). The coordinate permutations on eight sites already give all O(V): they act faithfully on the classes of weight-two words since complements have weight six. A hyperbolic basis count gives 35·16·9·4·2·1=40320 choices (successively choose a nonzero singular vector and singular dual, then recurse in the orthogonal complement). Hence the image of S₈, also of size 40320, is the entire group. Once one isometry is found, both inside lifts of each outside word are its chosen mask and the complement, which is exactly the full code. No other rebase or lift could change eligibility.

## Catalog reduction and exact check

From [the authors' optimal-code catalog](https://zenodo.org/records/15771416), the member `Optimal codes and hulls/F2-dimension8/18_8_6.2` is 173,750 bytes and gives 918 representatives. Exactly 907 are even. None has type (hull 4, 160 quadratic zeros); only twelve have (hull 2, 144). Their catalog IDs are **1, 98, 494, 630, 653, 655, 688, 705, 776, 778, 830, 903**. The script constructs an isometry for each and tests every weight-eight codeword meeting R in zero or two sites against every competing full codeword. The count of eligible rows is zero in all twelve lifts. The full five-erasure obstruction needs only one eligible unpinned row to contradict this census.

The member can be extracted without downloading the archive: the local ZIP header is at byte 222166422, compressed payload is 8312 bytes, and a range through 222177000 suffices. Its decompressed SHA-256 is `68ee0fbcc581b20d3cd6436849b01ba0d1135ddf2ab7002618a3045dbaf66baf`. Pass the decompressed member as the first argument.

```python
68ee0fbcc581b20d3cd6436849b01ba0d1135ddf2ab7002618a3045dbaf66baf  /tmp/era_18_8_6.2
173750 /tmp/era_18_8_6.2
import re,sys
z=open(sys.argv[1]).read()
def span(A):
    W=[0]
    for g in A: W += [g^w for w in W]
    return W
def b(a,c):return (a&c).bit_count()%2
def q(x):return (x.bit_count()//2)%2
def lift(D):
 V=span(D)
 rad=[j for j,v in enumerate(V) if all(not b(v,g) for g in D)]
 assert len(rad)==4 and all(not q(V[i]) for i in rad)
 U=[];S=set(rad)
 for t in range(1,256):
    if t not in S: U.append(t);S|={u^t for u in S}
 assert len(U)==6
 E=[e for e in range(128) if e.bit_count()%2==0]
 def iso(A,seen):
    j=len(A)
    if j==6:return A
    for x in E:
      if x not in seen and q(x)==q(V[U[j]]) and all(b(x,y)==b(V[U[j]],V[U[k]]) for k,y in enumerate(A)):
        ans=iso(A+[x],seen|{y^x for y in seen})
        if ans:return ans
 sample=iso([],{0});assert sample is not None
 F=[None]*256
 for u,m in zip(span(U),span(sample)):
    for t in rad:F[u^t]=m
 assert all(q(V[t])==q(F[t]) for t in range(256))
 W=[v|(f<<18) for v,f in zip(V,F)]
 W+= [w^(255<<18) for w in W]
 eligible=[]
 for t,w in enumerate(W):
   if w.bit_count()!=8 or (w>>18).bit_count() not in (0,2):continue
   if all(not x or x==w or (x&~w).bit_count()>=6 for x in W):eligible.append(t&255)
 S={0}
 for t in eligible:S|={s^t for s in S}
 rank=len(S).bit_length()-1
 return {'rank':rank,'eligible':len(eligible),'cols':len(set(sum(((W[1<<i]>>j)&1)<<i for i in range(9)) for j in range(26))),'chart':sample}
summary=[]; tested=[]
for s in z.split('?')[1:]:
 G=[int(x,2) for x in re.findall(r'(?m)^[01]{18}$',s)]
 h=int(re.search('HULL=(\\d+)',s).group(1)); W=span(G)
 if any(g.bit_count()%2 for g in G):continue
 t=h,sum(w.bit_count()%4==0 for w in W)
 summary.append(t)
 if t==(2,144):
    ident=int(s.splitlines()[0].split()[3]); val=lift(G); tested.append(ident)
    assert val['eligible']==0
assert len(z.split('?'))-1==918 and len(summary)==907 and (4,160) not in summary
assert tested==[1,98,494,630,653,655,688,705,776,778,830,903]
print(tested)

```

This is the quotient counterpart of the [named Gram-type result](https://github.com/eliottcassidy2000/math/blob/674f05484609daa95528db68fb7b1b31f6b1bdfe/research/elliptic-five-erasure-26-all-eight-saturated-gram-types.md): the component statistic does more than filter D; it determines the full lift orbit. The [23-lane two-port lift census](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md) instead had to enumerate millions of distinct lifts. Here the even-intersection condition supplies the isometry that removes that enumeration.
