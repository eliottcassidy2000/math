# Moving the six-driver address bank cannot save guard digits

The [fixed-bank guard calculation](./fermat-gilbreath-post-giant-modular-polynomial-sharp-53-59-and-guard-digits.md) gives per-address precision for an arbitrary integer-valued polynomial of degree at most five. Keep the six canonical targets 0 through 5, but permit any ten distinct integer sample addresses, not just the original consecutive reads. The minimum sum of guard exponents at primes 2,3,5,7 is respectively **50,26,10,6**. The respective minimum peak guard is **6,4,1,1**. The original ten consecutive addresses attain all eight minima simultaneously. This is an exact full-lattice result; it does not constrain the cheaper finite prime-driver menu.

## A global lower certificate from a shallow residue tree

Write h for the number of canonical targets, n for the number of sample addresses. For address j and target z the worst interpolation loss is the sum of the h−1 largest scores
`v_p(j−k)−v_p(z−k)`, over other addresses k (omit k=z). Maximize over z and zero. If a residue x is shared by address j modulo q=p^L, use only targets z in a different q-class, and exclude *all* addresses k in the q-class of z. For each other k, the negative valuation is exact. The positive valuation is exact except when k is in x, when L is a lower bound. Applying the score formula to these bounded scores gives a per-address lower bound valid for every actual lift of the residue multiset. Thus the finite certificate enumerates weak compositions of n into q parts, not address sets in a bounded interval. Address choices can be arbitrarily far away, even negative. The sharp certificates need only q=8,9,5,7 respectively. At q=4 the binary lower totals are only 46/5; mod 3 alone gives 24/3. This locates exactly where finer residues matter in this proof.

The score necessity is inherited from the interpolation setup: on a chosen h-subset, a single changed high-precision sample is a multiple of its Lagrange basis polynomial. Use the actual maximum denominator loss of that column on the canonical targets, so the resulting polynomial is p-integral on the target basis; a p-unit clears all remaining denominators. The other n−h reports are exactly the discrepancy budget. Dropping possible scores or lowering them therefore never overstates a necessary guard.

## Closed form for sparse collisions

Put m=min(h,p), b=n−h, and suppose h≥2, (m−1)(b+1)>n−1, and n≤2p. For any occupied class of size at least two, choose a target residue outside it containing at most b reads; the inequality guarantees one among the m−1 alternatives. Avoid that residue when selecting h−1 companions, including at least one from the read's own class. This forces one guard at every colliding read. At least 2 max(n−p,0) reads collide by pigeonhole (if there are C colliding reads, the number of occupied classes is at most n−C/2). The consecutive bank has each residue class size at most two and no two addresses congruent modulo p², so each colliding address needs at most one extra digit. Hence the minimum total is **2 max(n−p,0)**, and the peak minimum is the indicator of n>p. In particular the 5- and 7-adic results have a search-free proof.

## Replay (Python)

```python
def vals(p,L,h,n):
    q=p**L
    def v(a):
        if a==0:return L
        t=0
        while a%p==0:
            a//=p;t+=1
        return t
    trees=[[sorted(((v(j-k)-v(z%q-k),k) for k in range(q) if k!=z%q),
                   reverse=True) for z in range(h) if z%q!=j]
           for j in range(q)]
    c=[0]*q
    best=[10**9,10**9]
    def evaluate():
        g=[0]*q
        for j in range(q):
            if not c[j]:continue
            for row in trees[j]:
                r=h-1
                s=0
                for a,k in row:
                    t=min(r,c[k]-(j==k))
                    s+=t*a;r-=t
                    if r==0:
                        g[j]=max(g[j],s);break
        best[0]=min(best[0],sum(a*b for a,b in zip(c,g)))
        best[1]=min(best[1],max(g))
    def visit(j,n):
        if j==q-1:
            c[j]=n;evaluate();return
        for a in range(n+1):
            c[j]=a;visit(j+1,n-a)
    visit(0,n)
    return best
for p,L,expected in [(2,3,[50,6]),(3,2,[26,4]),(5,1,[10,1]),(7,1,[6,1])]:
    assert vals(p,L,6,10)==expected
```

No assumption that the worst arbitrary-lattice differences are realized by any consecutive-prime row enters this proof.
