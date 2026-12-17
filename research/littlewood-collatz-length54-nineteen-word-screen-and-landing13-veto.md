# The length-54 square-source census and the second chord at landing 13

For the marked depth-64 no-111 nondescending corridor and the first thirteen landings, the [exact suffix enumeration through 53](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md) extends to 19 possible OEO words at length 54, all at landing 5, and the same on both retained forward branches. **Eight fail an unramified odd-prime-square test; nine more are excluded on their actual Pell orbits by the two root divisibility marks; exactly two words remain.** There are actual infinitely many square-source witnesses at length 54 in the verified progression certificates below. This independently matches [Hadamard's sharpness construction](https://github.com/eliottcassidy2000/math/blob/c1102159e720036accb9667e9557462f473747b5/research/collatz-first-thirteen-sharp-length-54-square-source-witnesses.md).

There is another exclusion: **on branch 12 neither word can also have a square chord at landing 13**. The moduli 97 and 13 respectively suffice for the two words, on *all* rays of each word that meet the required root divisibilities. This extends the [mod-13 exclusion on the published pin-12 ray](https://github.com/eliottcassidy2000/math/blob/42be535657244c8eb2fe5b7e11b789392fcefef3/research/collatz-length54-pin12-no-landing13-chord-mod13.md); it does not veto an ordinary join, length greater than 54, or a pair of chords with no square rival required.

## Screen and certificates

In the [original replay](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md#exact-replay-nodejs), call `run(w,k,54,54)` in place of `run(w,k,46,53)`, numbering the 19 hits from zero in that order. For each word use its affine inverse outcome (r^2=(Ax+C)/D) and the landing-5 chord relation (x=(32q^2-85)/113). Eliminate the seed as in the source: the result is (X^2-KY^2=N) with (X=2^{27}q). For eighteen words (K=339) and (Y=3^{15}r); for word 17 only, (K=113), (Y=3^{16}r). A necessary raw norm test fails when an odd unramified inert prime divides (N) exactly once, since reducing modulo (p) forces both coordinates to vanish and then the equation fails modulo (p^2).

```
word index          2   4    7  8      10  11   12   14
rejecting prime     7  73  983  7  111767  23  757  821
```

On all the actual integral norm orbits of the other eleven words, just truncating the required divisions to (X=0\pmod{2^{10}}), (Y=0\pmod{3^8}) already leaves only words 1 and 17. For this exclusion the two congruences need not be tested at the same orbit index: a representative that cannot pass one on its full orbit is impossible. Include both signs of the second coordinate; changing the overall sign does not matter. The surviving words are

```
1   EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOEOOOOOOOOOOOOOOOOEO
17  EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOOOOOOOOOOOOOOOOEO
```

The independent witness certificates use explicit norm representatives and a modular exponent for each of three verified address/word pairs. They do check the *same* exponent for both full root divisions and the seed congruences. The resulting seeds are symbolic Pell powers (no need to expand them), with residues (4124580636508445691\pmod{2^{64}}) on pin 12 and (7765570359942963195\pmod{2^{64}}) on pin 14. At both residues the checked 64-bit word avoids 111 and every nonempty prefix has slope above one. Taking arbitrarily large positive powers in the same tested class therefore preserves all strict finite no-drop inequalities. On each word the source slope is below one, and its positive height is eventually less than the seed. Its final edge is different because the inverse begins E and the main incoming edge at step 5 was odd. The integer divisions at the reverse intermediate heights follow from the integral endpoint: a failed factor of 3 in a reverse numerator cannot be repaired by the later factor 2 or by the carry, which is a multiple of the old denominator. One may discard the finitely many seeds whose first finitely many forward iterates repeat the target, since each nonempty parity word has slope (3^a/2^b\ne1). The certified landing is then the first meeting with the initial main path.

Finally on pin 12 the landing-13 chord is ((27875x+44143)/8192). Substitute the same (x=(32q^2-85)/113) and evaluate on the surviving reduced norm orbits. Its entire residue set is ({46,52}) modulo 97 for word 1 and ({5}) modulo 13 for word 17. These are all nonsquares. Since these tests run over the full orbit modulo the chosen prime, no additional dyadic histories or ternary phases can evade them.

## Exact orbit and witness replay (Python with SymPy)

```python
from sympy.solvers.diophantine.diophantine import diop_DN
from sympy import factorint, legendre_symbol
from math import prod
C=[[0,"69797093780086011","97901262826926157"],[1,"69797093780086011","98042945235611725"],[2,"69797093780086011","98113786439954509"],[3,"69797093780086011","98220048246468685"],[4,"69797093780086011","98379440956239949"],[5,"69797093780086011","98618530020896845"],[6,"69797093780086011","98977163617882189"],[7,"69797093780086011","99515114013360205"],[8,"69797093780086011","100322039606577229"],[9,"69797093780086011","101532427996402765"],[10,"69797093780086011","103348010581141069"],[11,"69797093780086011","106071384458248525"],[12,"69797093780086011","110156445273909709"],[13,"69797093780086011","116284036497401485"],[14,"69797093780086011","125475423332639149"],[15,"69797093780086011","139262503585495645"],[16,"69797093780086011","159943123964780389"],[17,"209391281340258033","330558242093879527"],[18,"69797093780086011","101018275818008653"]]
veto=dict([[2,7],[4,73],[7,983],[8,7],[10,111767],[11,23],[12,757],[14,821]])
def mul(S,T,K,M):
 a,b=S;c,d=T
 return ((a*c+K*b*d)%M,(a*d+b*c)%M)
def pw(S,h,K,M):
 R=(1,0)
 while h:
  if h&1:R=mul(R,S,K,M)
  S=mul(S,S,K,M);h//=2
 return R
def orb(S,F,K,p):
 S=(S[0]%p,S[1]%p);R=S
 while True:
  yield R
  R=mul(R,F,K,p)
  if R==S:return
def visits(S,F,K,M,k):
 return any(R[k]==0 for sg in (1,-1) for R in orb((S[0],sg*S[1]),F,K,M))
active={}
for i,b,N in C:
 b,N=int(b),int(N)
 K=int(prod(int(p) for p,e in factorint(b).items() if e%2))
 if i in veto:
  p=veto[i]
  assert N%p==0 and N%(p*p)!=0 and legendre_symbol(K,p)==-1
  continue
 F=tuple(map(int,diop_DN(K,1)[0]))
 R=[tuple(map(int,S)) for S in diop_DN(K,N)]
 keep=[j for j,S in enumerate(R) if visits(S,F,K,2**10,0) and visits(S,F,K,3**8,1)]
 if keep:active[i]=(K,N,F,R,keep)
assert {i:q[-1] for i,q in active.items()}=={1:[8,11],17:[17,22]}
for i,p,target in [(1,97,{46,52}),(17,13,{5})]:
 K,N,F,R,ix=active[i]
 M=2**54
 coeff=pow(113*M*8192,-1,p)
 seen={((27875*(32*x*x-85*M)+44143*113*M)*coeff)%p
       for j in ix for sg in (1,-1) for x,y in orb((R[j][0],sg*R[j][1]),F,K,p)}
 assert seen==target and all(legendre_symbol(a,p)==-1 for a in seen)
W=[[1,["3752976418300","203833698615"],"564990639748835444827137723150486","1161590725675287202968924982345728","4124580636508445691","1101101101011011011011011011011011011011011011011011011011011011"],[1,["3752976418300","203833698615"],"325593954628253257684273996837014","1161590725675287202968924982345728","7765570359942963195","1101101101101011011011011011011011011011011011011011011011011011"],[17,["8731230768","819582413"],"15849755191841283285398887653881","1306789566384698103340040605138944","7765570359942963195","1101101101101011011011011011011011011011011011011011011011011011"]]
for i,S,h,J,n64,w in W:
 S=tuple(map(int,S));h,J,n64=map(int,(h,J,n64))
 K,N,F,RR,ix=active[i]
 assert S[0]**2-K*S[1]**2==N
 rden=3**(15 if K==339 else 16)
 M=2**91*rden*113
 x,y=mul(S,pw(F,h,K,M),K,M)
 a,b=pw(F,J,K,M)
 assert a==1 and b*b%M==0 # stride M*J preserves the marked register
 assert x%2**27==0 and y%rden==0
 q=x//2**27
 d=32*q*q-85
 assert d%113==0 and d*pow(113,-1,3**14)%3**14==1019
 assert d*pow(113,-1,2**64)%2**64==n64 and not '111' in w
 t=n64;a=b=1
 for s in w:
  assert t%2==int(s)
  if s=='1':t=(3*t+1)//2;a*=3
  else:t//=2
  b*=2
  assert a>b
```
