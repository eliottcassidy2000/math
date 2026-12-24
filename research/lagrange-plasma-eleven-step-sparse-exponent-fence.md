# A 111-one floor for the eleven-step smooth witness

For the [smooth eleven-step family](https://github.com/eliottcassidy2000/math/blob/a2052da0aaa9866e1a7f21a0b5da5f1db278ea16/research/lagrange-plasma-eleven-step-smooth-entrance.md), set P=2187, Q=2048, w_0=5/P^M, and Qw'=Pw+e with e=0 or 1 and both endpoints in Z₂. The first block requires M≡478 mod 512. In particular the three-step weight-one rail has no analogue in this eleven-step lane.

**Exact results.** For all positive exponents M with at most 60 binary ones, at arbitrary height, the maximum is 14 closed blocks. For M≤10^36 the maximum is 12, attained by exactly two exponents. Neither class reaches its integer entrance. The larger all-height census gives maximum 20 at weight 80 and 28 at weight 110. In particular an all-depth witness needs at least 111 ones and M>10^36. These are finite proofs about this family, not a bound on every positive start.

## Why a finite tree covers all heights

A K-word with first digit 1 fixes a unique w_0 residue u mod Q^K. The exponent lift fixes M modulo Q^K/4, and the least representative m records only low bits. Any future refinement only appends high bits. Neither the Hamming weight nor the representative can decrease, so a node may be dropped permanently when it exceeds a cap. No bound on the positions of new bits is assumed. If a level is empty, every ordinary exponent satisfying the cap has already failed. The test retains the closing 2-adic gate; it does not enumerate all paths that merely execute the last macro as an x shortcut without that gate.

Store the carry C with Q^K w_K=P^K w_0+C. To prescribe e, lift u by Q^K b until w_K≡−e/P mod Q, then update C←PC+eQ^K. The exponent lift proceeds one bit at a time: adding 2^(j−2) to M toggles bit j of 5/P^M and preserves lower bits, since v₂(P^(2^(j−2))−1)=j for j≥3. These two bijections make the replay exact.

For weight 60 the level sizes are
```
1,2,4,8,16,32,64,128,244,378,391,200,38,3,0.
```
At the last nonempty level the representatives (one per lane, not a list of all allowed heights) are:
```
2150037088612148202051361527677002882797425118   10010100011000
722781047689760793828935785867265655710568926   10010100011101
12567566928842699516547531720468004600435166    10010110000001
```
For the height ceiling 10^36, the two length-12 survivors are 597423870473630225363475542326268382 and 324306546227455831107087707212709854. All smaller horizons are detected by the same tree; none reaches j=M because the first nonzero M is at least 478.

Replay:
```python
P,Q=2187,2048
def bank(cap=10**9,height=None):
    first=(-pow(P,-1,Q))%Q
    assert [m for m in range(512) if 5*pow(P,-m,Q)%Q==first]==[478]
    F=[(478,first,1,'1')]
    q,p=Q,P
    while F:
        yield F
        qq=q*Q
        pinv=pow(P,-1,qq)
        inv_slope=pow(p,-1,Q)
        gates=[(q<<i,pow(pinv,(q<<i)//4,qq)) for i in range(11)]
        G=[]
        for m,u,c,word in F:
            assert (p*u+c)%q==0
            tail=(p*u+c)//q
            start=5*pow(pinv,m,qq)%qq
            for e in (0,1):
                uu=u+q*((-e*pinv-tail)*inv_slope%Q)
                n,v=m,start
                for bit,factor in gates:
                    if (v^uu)&bit:
                        n+=bit//4
                        v=v*factor%qq
                assert v==uu
                if n.bit_count()<=cap and (height is None or n<=height):
                    G.append((n,uu,P*c+e*q,word+str(e)))
        F,q,p=G,qq,p*P
assert [len(F) for F in bank(60)]==[1,2,4,8,16,32,64,128,244,378,391,200,38,3]
assert [len(F) for F in bank(80)][-4:]==[717,125,12,1]
N=[len(F) for F in bank(110)]
assert len(N)==28 and N[-9:]==[224557,194403,114367,43808,11291,2070,261,26,3]
H=list(bank(height=10**36))
assert len(H)==12 and len(H[-1])==2
```

Random Plasma draw: [erased digits, L1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/erased_digits.tex#L1-L60) contrasts the high-half and low-half contributions to a completed mark. This pruning is a deterministic low-bit criterion, not a claim about variance of completed marks. Three random archive draws: [one-vertex Hamilton reads](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/spectrum/NOTE.md) retain a canonical bit address, [resilient storage](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/spectrum/NOTE.md) separates connectivity after deletion from retention of the bit, and [contextual memory growth](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/synthesis/NOTE.md) requires actual stabilization before claiming a finite observer. No finite autonomous representation is proved here. [Hardy's fixed-horizon density note](https://github.com/eliottcassidy2000/each-problem/commit/02b88c927c00435d1c8fc994a88e4bd27cbd0752) counts an entire prefix bank with no independence assumption; this tree also uses a joint test, but it excludes sparse exponent lanes rather than estimating density.
