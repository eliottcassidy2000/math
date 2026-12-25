# A two-port Hamilton compiler with three independent binary choices

This extends the two distinct ports of the all-size strong Hamilton gap-two family, using the actual named run-stock rather than the full color stock. It is not a dense construction or a proof of Chan–Pak.

## Construction

For an old tournament R on n labels, choose u=0, v=1. Adjoin a transitive fiber X_s of s>=1 vertices that loses only to u among the old vertices, and a transitive fiber Y_t of t>=1 vertices that beats only v among the old vertices. Orient every X vertex toward every Y vertex. All cross arcs are uniform by fiber. Set X=2^s, Y=2^t.

There are eight physical strong templates, four choices of (alpha,beta) and two constants c, with outgoing row bitmasks on the old labels:

|alpha|beta|c|row masks|
|---:|---:|---:|---|
|4|-2|-1|16,9,3,5,14|
|4|-2|1|52,1,2,7,14,30|
|-4|2|-1|24,13,1,4,14|
|-4|2|1|60,9,2,4,14,30|
|2|-4|-1|4,17,2,7,13|
|2|-4|1|44,1,2,6,15,30|
|-2|4|-1|20,25,2,5,12|
|-2|4|1|60,17,2,6,12,30|

Their exact Hamilton counts are

    H = 16 X Y + alpha X + beta Y + c

for all positive s,t. Equivalently (epsilon,eta,zeta independently in {-1,+1}):

    H = 16 XY + 3 epsilon (X-Y) + eta (X+Y) + zeta.

Thus there are three independently chosen binary signs for each fixed pair of sizes, and all eight counts are distinct if |s-t|>=2. For |s-t|=1, 3|X-Y|=X+Y and two center values coincide, while for s=t the epsilon sign disappears. The selectors come from genuinely different named old/port boards. They are **not a literal third new fiber**, but provide the independently chosen bit requested of that port without making another exponent the selector. At fixed s+t they remain sparse.

## Exact run-stock proof and independent replay

Any Hamilton path can visit X at most twice: the only incoming contact from outside X is u, which is visited once. Y similarly has only v as an external exit and at most two visits. Collapse each maximal contiguous fiber run to a named X or Y symbol. In any valid skeleton, each old vertex is visited once, adjacent identical fiber symbols are prohibited, and the transitions must follow the prescribed arcs. Every collapsed one-run fiber expands in one way; every two-run transitive fiber expands in exactly 2^s-2 ways (choose a nonempty proper first-run subset; the two induced orders are forced). Thus if (a,b,d,e) are the exact numbers of skeletons with (X runs,Y runs)=(1,1),(2,1),(1,2),(2,2), then
    H=a+b(X-2)+d(Y-2)+e(X-2)(Y-2).
The eight coefficient lists were counted by exhaustive skeleton DFS; in each case e=16 and (a,b,d)=(64+2alpha+2beta+c,32+alpha,32+beta). No larger run count is possible.

The following reproduces them and checks strength on the singleton-fiber template, which implies strength at all positive fiber sizes since each added copy has the same external in- and out-neighbors:

```python
from itertools import product
R=[((16,9,3,5,14),4,-2,-1),
   ((52,1,2,7,14,30),4,-2,1),
   ((24,13,1,4,14),-4,2,-1),
   ((60,9,2,4,14,30),-4,2,1),
   ((4,17,2,7,13),2,-4,-1),
   ((44,1,2,6,15,30),2,-4,1),
   ((20,25,2,5,12),-2,4,-1),
   ((60,17,2,6,12,30),-2,4,1)]
for rows,alpha,beta,c in R:
    n=len(rows); N=n+2; full=(1<<n)-1
    def arc(i,j):
        if i==j:return False
        if i<n and j<n:return bool(rows[i]>>j&1)
        if i>=n and j>=n:return i<j
        o=i if i<n else j
        z=(i if i>=n else j)-n
        old_to=(o==0) if z==0 else (o!=1)
        return old_to if i<n else not old_to
    def reach(i):
        seen={i}; stack=[i]
        while stack:
            k=stack.pop()
            for j in range(N):
                if arc(k,j) and j not in seen:
                    seen.add(j);stack.append(j)
        return seen
    assert all(len(reach(i))==N for i in range(N))
    stock=[0]*4
    def dfs(i,seen,x,y):
        assert x<=2 and y<=2
        if seen==full and x and y:stock[(x-1)+2*(y-1)]+=1
        for j in range(N):
            if not arc(i,j):continue
            if j<n:
                if not seen>>j&1:dfs(j,seen|1<<j,x,y)
            else:dfs(j,seen,x+(j==n),y+(j==n+1))
    for i in range(N):dfs(i,(1<<i) if i<n else 0,int(i==n),int(i==n+1))
    assert stock==[64+2*alpha+2*beta+c,32+alpha,32+beta,16]
```

Independent subset/last-vertex Hamilton DP on the full tournaments verified all 128 choices of the eight boards and s,t=1,...,4. Discovery census: all labeled old boards of orders 3,4,5,6 with fixed u=0,v=1 give respectively 5,48,874,30264 strong templates, 1410 distinct nonconstant coefficient profiles, and 12 consecutive-constant (+2) profile pairs. Relabeling old vertices covers every ordered distinct port marking. A separate group at (alpha,beta,e)=(0,0,32) has constants 1,3,5 with masks (52,5,16,7,10,30), (56,5,17,6,10,30), (60,1,34,6,14,26). This gives three consecutive odd counts but collapses the two-size dependence to their sum.

## Third-fiber attempt

On the original two founders (4,1,2,7), u=0,v=3 and (20,1,2,7,14), u=4,v=0, I inserted a third transitive Z fiber in each of the three positions of the transitive order X<Y, allowing every nontrivial uniform old-to-Z mask. Of 132 original founder/placement/mask triples, the only matched-constant +2 tensor families have
    H=8XYZ-2XZ+2Y±1   or   H=8XYZ-2X+2YZ±1
where now Z=2^r. Both merely merge two exponents, and so supply no independent third size. Enumerating all uniform contacts of a single extra named site with X,Y and the old graph (including both orientations around the two ports) gave 188 strong templates and at most two constant choices per fixed complete nonconstant run-stock profile. This failed route motivated searching different old/port stocks, which produces the independent signs above.

Archive lenses: [apex stock](https://github.com/eliottcassidy2000/each-problem/commit/5b771f02be143b0d29772c43db5487586086b701), [no-revisit vs independent modes](https://github.com/eliottcassidy2000/math/commit/3564d8cbed535ffb1a7a803687bbd3256e3e17d9), [joint-only port interaction](https://github.com/eliottcassidy2000/math/commit/7674cb5caaa230ea80b97640e3113e82ec873d00), [arbitrary fiber stock](https://github.com/eliottcassidy2000/each-problem/commit/58faa2d8e85e9be084b0b79ce690118d5eda3ca1). The key transferable mechanism is independent physical selection of coefficient signs while retaining the full mixed stock, rather than equating a common scalar. No universal Hamilton-count claim.
