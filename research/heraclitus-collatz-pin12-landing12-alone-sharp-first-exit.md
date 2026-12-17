# A square chord at landing 12 alone forces the first corridor exit

The [length-75 ordinary join families on the 12/13 double-square ray](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md) exist on the coarse progression. The [dyadic lift audit](https://github.com/eliottcassidy2000/math/blob/a5b5ebf6461d696fcdd10060a441c3e98286d7ba/research/collatz-branch12-depth64-dyadic-register-and-sharp-71-double-chord-joins.md) excludes them from the narrower depth-64 corridor. A simpler, stronger statement does not need the landing-13 square at all.

For every positive pin-12 seed (x on the named progression), if its landing-12 chord is q², then q is even and the first exit from the no-drop, no-111 corridor is **exactly**:
- step **15**, by dropping below x, if q=0 mod 4;
- step **17**, by a run of three odd shortcuts, if q=2 mod 4.

Both alternatives occur for infinitely many integral seeds carrying the landing-12 chord. Therefore 16 is the sharp maximum corridor depth with that single chord on pin 12. In particular no 12/13 ordinary rival, at any inverse length, can repair the depth-64 obstruction. The all-length assertion is about this chord and marked progression, not about general Collatz.

## The first exit is a two-bit read of the root

The first 12 steps on the coarse branch put q²=(10657x+13349)/4096. On the named progression x=x₀+S v, with x₀=1019+512·3^14·12 and S=8192·3^14, its right side is even. If q=0 mod 4 then q²=0 mod 8, which forces x=7163 mod 2^15. The first fifteen shortcut bits are 110110110101100. There is no triple of ones in the word. Every prefix through 14 has slope 3^o/2^j>1 and a nonnegative intercept. At 15 the value is (19683x+44143)/32768, strictly below x for every positive seed in this class since its least representative is 7163.

If q=2 mod 4 then q²=4 mod 32, giving x=89083 mod 2^17. The first 17 bits are 11011011010110111. No prefix through 17 has slope ≤1, and the first triple of ones ends at 17. A finite shortcut word is determined by the corresponding seed mod 2^j, since the affine numerator gains at most one lost binary digit per step.

For the simultaneous 12/13 chord one can recover the second alternative without any Pell orbit: eliminating the seed gives 27875q²−21314r²=−24006. Modulo 8 this is 3q²−2r²=2, forcing q²=4 and r²=1 modulo 8. This is consistent with the published forced 111, but the one-chord dichotomy also covers the other dyadic root branch and why it cannot survive instead.

## Exact replay and infinitude

The two explicit root progressions have common stride 203888402532. Both preserve `q² ≡ (10657x₀+13349)/4096 mod (2·10657·3^14)`, which gives the marked integer seed x by the chord formula. They also preserve q mod 4. Taking sufficiently large indices makes x exceed any fixed seed floor from the original audit.

```python
a,b=10657,13349
x0,S=1019+512*3**14*12,8192*3**14
R=(a*x0+b)//4096
assert (a*x0+b)%4096==0 and a*S%4096==0 and R%2==0
T=203888402532
assert T%4==T%(a*S//4096)==0
for q,r in [(108946053196,0),(7001851930,2)]:
    assert q%4==r and (q*q-R)%(a*S//4096)==0
    x=(4096*q*q-b)//a
    assert x>0 and (4096*q*q-b)%a==(x-x0)%S==0
for sq,k,expected in [(0,15,"110110110101100"),(4,17,"11011011010110111")]:
    x=(4096*sq-b)*pow(a,-1,2**k)%2**k
    y=x;w="";A,B=1,0
    for j in range(1,k+1):
        odd=y%2;w+=str(odd)
        if odd:y=(3*y+1)//2;A,B=3*A,3*B+2**(j-1)
        else:y//=2
        if j<k or k==17: assert A>2**j
    assert w==expected
    if k==15: assert "111" not in w and (A,B)==(19683,44143) and y<x
    else: assert w.index("111")==14
```

Everything here concerns the forward corridor and a **chord** square; neither existence nor squareness of an inverse rival is inferred.
