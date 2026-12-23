# Largest positive entropy chart panel of binary 2-planes in four dimensions
Cycle 194/223, manifest 000179 (braid conjugacy; title only). Independent finite geometry.

For all 35 planes in F₂⁴ the rank-entropy Gram H is indefinite with 20 negative directions, but a selected chart panel may glue positively. The maximum size of a PSD principal panel is exactly **11** (computer-assisted exact exhaustive certificate below). This improves the inertia-only bound 15. Each plane is encoded as the increasing triple of nonzero vectors x,y,x XOR y (vectors numbered 1..15). Diagonal entries are 2, other entries 1 iff two triples meet, else 0.

An attaining panel in this order:
(5,9,12),(6,8,14),(3,5,6),(5,8,13),(2,4,6),(6,10,12),(7,8,15),(1,4,5),(1,2,3),(3,8,11),(3,9,10).
Integer Schur elimination, multiplying each remaining Schur block by its positive pivot then dividing its entries by their positive gcd, yields pivot sequence 2,4,2,4,2,0,4,0,1,0,0. Each zero pivot has zero remaining row. Thus rank 7 and PSD exactly.

## Exhaustive upper certificate
GL₄(F₂) acts transitively on individual planes, so it suffices to rule out 12-subsets containing the lexicographically first plane. PSD is inherited by all smaller subsets. At each step the remaining matrix is a positive scalar multiple of the actual Schur complement of positive pivots. A zero pivot cannot coexist with a nonzero off-diagonal; a negative updated diagonal cannot occur in any PSD extension containing the pivot. The following complete Python replay uses only exact integers (all divisions checked), retaining the increasing-order choices. It visits 80,810 recursive states, makes 4,446,743 exact divisions, and returns False.

```python
P=[(x,y,x^y) for x in range(1,16) for y in range(x+1,16) if (x^y)>y]
G=[[2 if i==j else int(bool(set(a)&set(b))) for j,b in enumerate(P)] for i,a in enumerate(P)]
nodes=steps=0
def search(A,ids,depth,prev):
    global nodes,steps
    nodes+=1
    if depth==12: return True
    for k in range(len(ids)-(12-depth)+1):
        p=A[k][k]
        if p<0: continue
        J=[j for j in range(k+1,len(ids)) if
            ((A[k][j]==0 and A[j][j]>=0) if p==0 else
             (p*A[j][j]-A[k][j]**2>=0))]
        if depth+1+len(J)<12: continue
        if p==0: B=[[A[i][j] for j in J] for i in J]
        else:
            B=[]
            for i in J:
                row=[]
                for j in J:
                    v=p*A[i][j]-A[i][k]*A[k][j]
                    assert v%prev==0
                    row.append(v//prev); steps+=1
                B.append(row)
        if search(B,[ids[j] for j in J],depth+1,p if p else prev): return True
    return False
J=list(range(1,35))
B=[[2*G[i][j]-G[i][0]*G[0][j] for j in J] for i in J]
assert not search(B,J,1,2)
assert (nodes,steps)==(80810,4446743)
```
Exact JS BigInt equivalent was executed twice, including divisibility checks; the Python is the portable transcription. This is a finite computer-assisted optimum rather than a classification at larger q,n. It supplies an actual chart-selection problem: normalized coordinate overlap alone cannot select a maximally positive panel.

Archive: Singer/Petersen fifteen 9f4ad9a9dc7bd964b17d23d1fd83de7c864f4fab, overlap-concentration dilemma 3b1bed1ac9356e4be5a5d8b856c39ba9fe96d9da, signless-Laplacian least-eigenvalue certificate e448ad7eb0eb9a169a352aff368776bb335f9696. Peer connection: the marked-core Gram rank and its named maximum-row restriction suggest retaining the PSD panel as a local gluing register.
