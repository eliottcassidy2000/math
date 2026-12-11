# Four marks block all three large classical cyclic Sidon charts

**PROVED, restricted chart obstruction.** The Sidon set \(S=\{0,1,3,11\}\) cannot occur in a single Bose–Chowla or Singer cyclic chart in **any** characteristic, and it can occur in a prime Ruzsa chart only at \(p=7\). The restrictions hold after cyclic affine equivalence, or after a fixed integer dilation of the seed, provided the four marked residues remain distinct. This improves the earlier [five-mark obstruction](erdos44_five_marks_three_classical_cyclic_chart_obstruction_erdos_20261211.md) to four marks, including when the characteristic is allowed to vary. It is not a refutation of [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

The positive differences of \(S\) are \(1,2,3,8,10,11\), all distinct. Shift by 1 for the positive integer convention.

## The three obstructions

**Bose–Chowla.** The normalized chart is the affine line through \(1,u\) in \(\mathbb F_{q^2}\), not through zero, and \(u\notin\mathbb F_q\) (this necessity does not require primitivity). By mark 3, \(u^q=-1-u\). Put \(w=u(u+1)\in\mathbb F_q\). The fourth mark requires \(P_{11}(u)=P_{11}(-1-u)\), \(P_m(z)=1+\cdots+z^{m-1}\). The exact factorization is
\[
 P_{11}(z)-P_{11}(-1-z)
 =-z(z+1)(2z+1)\bigl(z(z+1)+2\bigr)
       \bigl(4(z(z+1))^2+5z(z+1)+2\bigr).
\]
In characteristic 2 this is just \(w^3\); hence \(u=0\) or 1, impossible. In odd characteristic \(2u+1=0\) also puts \(u\) in the base field. The factors \(w=0\) or \(w=-2\) do likewise, using \(u^2+u-2=(u-1)(u+2)\). Finally when \(4w^2+5w+2=0\), set \(t=1+4w\). Then \(t^2+3t+4=0\), so \(t=(t+2)^2\). Thus \((2u+1)^2=t\) splits over \(\mathbb F_q\), also impossible. No generator-order issue is needed.

**Singer.** Normalize the line to span \(1,u\); here \(u\) has degree 3 and \(u^3=Au+B,\ B\ne0\). By the [coefficient formula](erdos44_four_marks_fixed_characteristic_classification_erdos_20261211.md), the \(u^2\) coefficient at exponent 11 is \(B(4A^3+B^2)\). In characteristic 2 or with \(A=0\) it is nonzero. Otherwise the required cancellation gives \(A^3/B^2=-1/4\). Then \(v=(A/B)u\) solves
\[
 4v^3+v+1=(2v+1)(2v^2-v+1)=0.
\]
It cannot have degree 3. Again, the required membership equations themselves fail, before any projective order test.

**Prime Ruzsa.** With modulus \(p(p-1)\), its CRT coordinates have the form \((j,g^j)\), with \(g\) primitive. After any cyclic affine chart normalization (and fixed dilation), the marks must obey \(v^s=1+(v-1)s\) in \(\mathbb F_p\). Here \(v\) is the effective unit base and \(v\ne1\): the latter would repeat the first CRT coordinate, so two distinct marks could not occur. A zero slope in the second coordinate is likewise impossible since the graph permutation has no repeated second coordinate. The third mark gives \(P_3(v)=3\), hence \(v=-2\). Now \(P_{11}(-2)=683\), so \(p\mid 683-11=672=2^5\cdot3\cdot7\). The primes 2 and 3 violate \(v\ne0,1\). For \(p=7\), \(g=5\) works: \(s\mapsto36+25s\bmod42\) sends the four marks into the chart, at residues \(36,19,27,17\).

The Bose membership proof does **not** characterize relative difference sets by their difference table. For a concrete distinction, \(\{0,1,3,11,20\}\bmod24\) covers every difference outside the subgroup \(\{0,6,12,18\}\) exactly once and has no differences inside that subgroup. It is a relative difference set of the same parameters as a \(q=5\) Bose chart, yet contains all four forbidden marks and is therefore not a classical Bose chart up to cyclic affine change.

## One-point patching in the cyclic group: exact reduction to matching

**The following is about cyclic Sidon patching, not lifting representatives and discarding wrapped equations.** Let \(D\) be any cyclic Sidon set (unordered sums including repeats are distinct), and \(x\notin D\). For every \(c\in D\) such that \(x-c\) is an old nonzero difference, let \(x-c=d-e\) be its unique ordered representation. Then \(x+e=c+d\). The map \(c\leftrightarrow d\) is an involution of the eligible elements. Its orbits are pairs or fixed singletons. Call the orbit count \(J\), and attach to each orbit its third element \(e\). This \(e\) is outside the orbit, because otherwise \(x\in D\). The third elements are all distinct, by the Sidon sum condition. A deletion hits at most two constraints: its own orbit, if eligible, and one orbit as a third element.

Let \(G\) have the orbits as vertices, joining two when some old point hits both. The minimum to delete for all collisions \(x+e=c+d\) is exactly \(J-\nu(G)\), with \(\nu\) the maximum matching size. A matching allows one shared deletion per matched pair and one deletion for each unmatched orbit. Conversely, assign each hit orbit to one of its deleted points; the points assigned two orbits form a matching, so at least \(J-\nu(G)\) deletions were necessary.

The only remaining collision is \(2x=c+d\), with at most one unordered old pair, allowing \(c=d\). If it exists, force deletion of one of its endpoints \(y\), discard every orbit constraint hit by \(y\), and take one plus the matching formula on the remaining induced orbit graph, minimized over the at most two choices. This gives the exact cyclic patch optimum. In particular if \(m\) old points were eligible then the optimum is at least \(\lceil m/4\rceil\), since \(J\ge m/2\) and a deletion hits at most two.

- In a Singer chart every nonzero difference is represented, so \(m=|D|\).
- In a Bose chart the missing differences form the base-field multiplicative subgroup (including the zero additive residue). Two points of its affine line cannot have a ratio in the base field since the line avoids 0. Counting its \(q(q-1)\) represented differences gives all differences outside that subgroup, and the chart meets each coset at most once. Therefore \(m\ge |D|-1\).
- In prime Ruzsa, every CRT difference with both coordinates nonzero occurs once: at nonzero exponent difference \(i\), the change in the value coordinate ranges over \((g^i-1)\mathbb F_p^\times\). At most two old points share an individual coordinate with \(x\), so \(m\ge|D|-2\).

Consequently any large one-chart construction patched to include \(S\) **and remain cyclic Sidon** must delete at least a quarter of the old points minus \(O(1)\); new insertions do not remove these mandatory old-point deletions. This says nothing by itself about integer patching, multi-chart construction, or nonclassical relative difference sets.

## Exact replay (439 omitted-point patches)

The finite check uses 13 small classical difference-set charts and the relative-but-not-Bose example, and compares the full formula with exhaustive deletion. The doubling collision strictly raises the optimum in 114 cases.

~~~python
from functools import lru_cache
cases = [
 (7,[0,1,3]),(13,[0,1,3,9]),(21,[0,1,4,14,16]),(31,[0,1,3,8,12,18]),
 (6,[4,5]),(20,[16,17,14,3]),(42,[36,19,32,27,16,17]),
 (110,[100,101,92,63,104,65,86,7,58,39]),
 (156,[144,145,134,99,16,149,90,115,152,57,10,59]),
 (3,[1,2]),(8,[6,1,7]),(24,[15,10,1,17,14]),(48,[20,1,18,21,27,6,31]),
 (24,[0,1,3,11,20])]
count = extra = 0
for M,D in cases:
    k=len(D)
    diff={(D[i]-D[j])%M:(i,j) for i in range(k) for j in range(k) if i!=j}
    assert len(diff)==k*(k-1)
    for x in set(range(M))-set(D):
        E=[]
        own={}
        for i,c in enumerate(D):
            pair=diff.get((x-c)%M)
            if pair is not None and i<=pair[0]:
                j,e=pair
                own[i]=own[j]=len(E)
                E.append((i,j,e))
        adj=[0]*len(E)
        hit=[0]*k
        for i,(c,d,e) in enumerate(E):
            for v in (c,d,e):
                hit[v]|=1<<i
            if e in own:
                j=own[e]; adj[i]|=1<<j; adj[j]|=1<<i
        @lru_cache(None)
        def match(w):
            if not w:
                return 0
            i=(w&-w).bit_length()-1
            v=w^(1<<i)
            return max([match(v)]+[1+match(v^(1<<j))
                       for j in range(len(E)) if (adj[i]&v)>>j&1])
        def cost(w):
            return w.bit_count()-match(w)
        F=(1<<len(E))-1
        Q=[(i,j) for i in range(k) for j in range(i,k)
           if (D[i]+D[j]-2*x)%M==0]
        assert len(Q)<=1
        pred=cost(F) if not Q else 1+min(cost(F&~hit[i]) for i in Q[0])
        got=min(w.bit_count() for w in range(1<<k)
                if (not Q or any(w>>i&1 for i in Q[0]))
                and all(any(w>>i&1 for i in e) for e in E))
        assert pred==got
        extra+=got>cost(F)
        count+=1
assert (count,extra)==(439,114)
~~~

The remaining interval question sees only those modular collisions whose chosen representatives do not wrap. The cyclic formula is a reduction for the full system, not a license to keep all of its matching edges after that pruning.
