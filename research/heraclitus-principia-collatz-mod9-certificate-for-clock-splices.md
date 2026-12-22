# A mod-9 certificate detects every zero-clock Collatz splice

The [read-only Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) isolates the moving minimum as the missing step. [Lagrange’s exact quotient clock](https://github.com/eliottcassidy2000/math/blob/a5c26240debef1eacda4288f4e5bf4d16f143cfb/research/lagrange-collatz-virtual-clock-and-first-invisible-ferrers-seam.md) asks whether bounded information detects a change of physical route when the virtual and actual halving counts agree. Yes: one local ternary lift suffices, uniformly in depth.

Let n be the least positive odd 3-free representative of a phase and m the least representative of its next phase. This can mean the successive synchronous phases of a hypothetical divergent component or the depth-r and depth-(r-1) inverse fibers of the same odd 3-free endpoint. Put a(n)=v2(3n+1), y=U(n)=(3n+1)/2^a(n). The following criterion does not need any approximate height clock:
```
y = m   if and only if   2^a(n) m mod 9 belongs to {4,7}.
```
Thus on the zero-charge branch of Lagrange's clock, put K in place of a(n) and retain only m mod 9, or the single bit recording this test. It certifies whether the edge is physically there. In particular, **no zero-charge bad seam has y congruent to m modulo 9**. The claim is not that the virtual clock alone decides a seam, nor that a detected seam forces descent of an orbit.

**Proof.** A candidate inverse step from m with index a is x=(2^a m-1)/3. It is positive, odd and 3-free exactly when 2^a m mod 9 is 4 or 7. If y=m then x=n, which has all those properties. Conversely, suppose the test passes. The candidate x belongs to the same source phase as n: in the finite case it reaches the same endpoint in r steps; in the stationary case it reaches m in one step and the synchronous phase relation pulls back. By minimality x>=n. By minimality of m, m<=y, so x<=(2^a y-1)/3=n. Both inequalities are equalities. No special form for the carry and no future power-of-two exit enters the argument.

## Mod 3 really can miss the obstruction

At depth six, z=305 has source minimum 3425, tail minimum 2563, and physical successor 2569. The source budget is 13, the tail minimum budget is 11, and the actual first exponent is 2. The virtual exponent therefore agrees, but the physical successor exceeds the shortest tail by 6. Both tail states are 1 modulo 3. The product 4*2563 is 1 modulo 9, so the forbidden inverse would produce a multiple of 3. By contrast the genuine edge 25 to 19 toward z=5 has both budgets (12,10), first exponent 2, and tail minimum 1 mod 3. Hence the local test cannot generally replace m mod 9 by m mod 3, even while retaining the common clock reading and depth.

The finite enumeration over odd 3-free endpoints modulo 2*3^(r+1) gives zero bad zero-charge seams through depth four, four in depth five (none agreeing mod 3), and 24 in depth six (four agreeing mod 3). The four depth-six classes in the last category are 305,1439,1813,3433. For these depths a 4r inverse budget always exists: try the first two exponents of the required parity at every inverse step, excluding the one that would yield a multiple of 3. A smaller total budget gives a smaller start since every intermediate 3-free odd state reaching z>1 is at least 5 and (16/15)^6<2; at equal budget compare integer start values. Admissibility and the ordering of equal-budget words are unchanged over the endpoint residue class. The modulus and finite census concern only the rooted controls.

```python
def best(z,r):
    for E in range(r,4*r+1):
        out=[]
        def visit(y,k,b,last):
            if not k:
                if not b: out.append((y,E,last))
                return
            for a in range(b if k==1 else 1,b-k+2):
                t=(y<<a)-1
                if t%3==0 and t%9!=0: visit(t//3,k-1,b-a,a)
        visit(z,r,E,0)
        if out: return min(out)
for r,number,lifted in [(2,0,0),(3,0,0),(4,0,0),(5,4,0),(6,24,4)]:
    bad=[]
    for z in range(5,2*3**(r+1)+5,2):
        if z%3==0: continue
        n,E,a=best(z,r)
        m,A,_=best(z,r-1)
        y=(3*n+1)>>a
        assert (y==m)==(((1<<a)*m)%9 in (4,7))
        if E-A==a and y!=m: bad.append((z,(y-m)%3))
    assert len(bad)==number and sum(d==0 for _,d in bad)==lifted
```

## Three old interfaces worth testing in other inverse tables

- [Dodecahedral Golay axes](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/riemann_petersen_golay_axis_parity_transport_20261211.md): an odd permutation exchanges the two repair coordinates, although the unmarked Gram read does not see the exchange. This suggests trying a single transported compatibility bit before retaining a full splice label, as done here.
- [The fixed Airy stress pentagon](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md): the pressure and angular companions give distinct transports; endpoint contraction can drop the named intermediate sample. Its analogue is retaining the ternary eligibility of the middle state even when the additive integer clock matches. It is not the same transport law.
- [Session 211's Monster–square-sum interface](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/session211/square-sum-port-bridge/sources/monster_levels_square_sum_7_21_20261022.md): the level 1|2|6 supersingular prime filters and the separately checked concrete square-sum edges are different invariants. Its lesson is to test a proposed coarse filter against the named edge at the next level, rather than treating persistence of a count as preservation of a route.
