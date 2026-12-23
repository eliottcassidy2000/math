# Complete signed nonlinear palette of AG(3,3) rainbow resolutions
Rotation 103/223, 000077 tree 034bca65dc3a1b704c8b377a15053049b654c627. Source title only prompts a triple/phase comparison in independent finite geometry.

Use the [ternary line-weight syndrome](https://github.com/eliottcassidy2000/math/commit/ca41500b6195c578d731e8e0925405a529b5bd4e) on 117 physical lines. Every chart has a fixed plane baseline and signed defect 0 for the162 affine-linear options, +1 or −1 for the243 each of nonlinear options. Let P,N count the +1 and −1 charts among 13 omitted planes in an entire rainbow resolution.

**Theorem.** The exact set of realized (P,N) is
 { (p,n)∈Z_≥0² : 2≤p+n≤13 and p≡n mod3 }.
There are exactly **34** realized profiles; every nonlinear cost 2,3,…,13 occurs. The numbers of sign profiles by cost k=0,…,13 are (0,0,1,2,1,2,3,2,3,4,3,4,5,4). In particular cost2 must be opposite defects, cost3 is a one-sign triangle (all + or all −), and cost13 permits the four phase pairs (2,11),(5,8),(8,5),(11,2). There is no additional aggregate signed-phase obstruction beyond the ternary balance and the separately proved all-affine exclusion.

## Necessity and sufficiency
Necessity: summing physical line weights over all spreads exactly equals global total, hence signed defects sum to zero in F3. Cost0 excluded by the [exact cover search](https://github.com/eliottcassidy2000/math/commit/4373b18dc55dcc5cd1d31c7e9aebfd08a59a24); cost1 violates the ternary phase. At most13 charts.

Sufficiency: explicit full witnessed resolutions for every one of the 34 possible pairs. To discover, use named exact cover with independent budgets for both nonlinear signs; prune when a remaining plane has no option of an allowed sign or an uncovered line has no permitted covering row. A first nonlinear chart can be taken to be representative with matching sign; this is only a search convenience, since the explicit witnesses alone suffice. All 34 targets were found in ≤1355 visited search nodes each, then independently verified by direct physical line coverage, not solver status. The verification below also rechecks the full 8424 chart/plane sign-weight table and every witness. A witness row begins p,n followed by 13 mapping strings in increasing omitted-plane label order.

## Standalone exact certificate
```python
from collections import Counter
from itertools import product
def mod(x):return x%3
def vec(i):return (i%3,i//3%3,i//9)
def enc(v):return sum((x%3)*3**i for i,x in enumerate(v))
def sc(v,t):return tuple(t*x%3 for x in v)
def add(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))%3
def norm(v):return sc(v,pow(next(x for x in v if x),-1,3))
def key(u,p):
    u=norm(u); k=next(i for i,x in enumerate(u) if x)
    return 27*enc(u)+enc(add(p,sc(u,-p[k])))
def dv(a,b):return ((a%3-b%3)%3,(a//3-b//3)%3)
def add2(x,y):return ((x%3+y%3)%3)+3*((x//3+y//3)%3)
def sc2(x,t):return (x%3*t%3)+3*(x//3*t%3)
maps=[]
def gen(A):
    if len(A)==9:
        b=A[0];u=add2(A[1],sc2(b,2));v=add2(A[3],sc2(b,2))
        affine=all(x==add2(b,add2(sc2(u,i%3),sc2(v,i//3))) for i,x in enumerate(A))
        maps.append((A,affine));return
    k=len(A)
    for j in range(9):
        if j in A:continue
        if all((dv(k,i)[0]*dv(j,x)[1]-dv(k,i)[1]*dv(j,x)[0])%3 for i,x in enumerate(A)):
            gen(A+(j,))
gen(())
assert len(maps)==648
V=[vec(i) for i in range(27)]
D=[u for u in V if any(u) and norm(u)==u]
L=sorted({key(u,p) for u in D for p in V})
idx={k:i for i,k in enumerate(L)}
W=list(map(int,"100000000000002002000002011000002002001000111002201122010102000011210122012001102022202020020220010020101222010001212"))
B=[2,1,2,2,1,1,1,1,0,1,1,1,2]
catalog={}
for k,l in enumerate(D):
    w=next(u for u in V if dot(l,u)==1)
    e=next(u for u in V if any(u) and dot(l,u)==0)
    f=next(u for u in V if any(u) and dot(l,u)==0 and norm(u)!=norm(e))
    T=[[idx[key(add(w,add(sc(e,x),sc(f,y))),add(sc(e,i),sc(f,j)))]
        for j in range(3) for i in range(3)] for y in range(3) for x in range(3)]
    C={}
    for A,aff in maps:
        S={T[i][j] for i,j in enumerate(A)}
        phase=(sum(W[i] for i in S)-B[k])%3
        assert (phase==0)==aff
        C[''.join(map(str,A))]=(S,phase)
    catalog[enc(l)]=C
RAW="""0 3 036274185 174306852 138246057 615480237 507183642 527036418 831426075 372804156 462850317 705246381 480615237 804615723 258360714
0 6 036274185 147036258 138246057 615480237 624138570 327516408 625831470 418263057 237615480 751842036 460528371 570184632 840327165
0 9 036274185 174630528 138246057 615480237 752603841 246751308 047823165 381742506 825064173 714652830 285417630 570184632 407825316
0 12 036274185 460327815 138246057 615730284 284705316 813652407 805426371 705841326 258163074 526308147 238750614 428561073 328506471
1 1 036274185 048561723 147036258 318750264 381705246 236058174 273165084 852174306 528174630 723048561 705381246 426318507 603147582
1 4 036274185 048561723 237480615 147036258 480615237 815460327 804156372 631275480 561372480 751842036 480561372 316407825 417630285
1 7 036274185 048561723 237480615 147036258 236058174 506471328 264158370 723048561 317582406 813057462 581703642 631275480 407615283
1 10 036274185 048561723 237480615 527036418 284705316 832650147 623571408 138274650 705841326 308246751 815724306 426815037 632570184
2 2 036274185 048561723 237480615 147036258 480615237 815460327 604183572 327840165 417063852 528704613 480561372 714603825 624705813
2 5 036274185 048561723 237480615 147036258 480615237 506471328 561073428 428570631 317462850 615427830 630528174 831470625 732651840
2 8 036274185 048561723 237480615 147036258 274650138 832650147 805426371 631740582 752804316 318257460 471265083 527048163 407615283
2 11 036274185 470361852 136075824 825730641 471328506 416057832 613528704 265317480 752804316 603427518 036274185 526074138 316284705
3 0 037426815 804156372 138570624 624570138 831750642 460327815 528306417 318264750 516408327 825036471 036714582 723561048 257460318
3 3 036274185 048561723 237480615 147036258 480615237 725814630 426318507 517632480 651273408 480237615 831725046 380247165 814630725
3 6 036274185 048561723 237480615 147036258 317582406 526074138 460528371 480615237 613507482 381406275 623148507 814630725 741803625
3 9 036274185 048561723 236058174 157630248 284705316 723508641 481063572 632570184 317462850 850317462 605823174 526074138 472651803
4 1 036274185 048561723 147036258 246705381 370285461 306852174 841065723 642137580 852174306 462570381 183507642 571408623 705381246
4 4 036274185 048561723 237480615 147036258 380715264 570624138 506471328 723508641 417063852 615427830 273605481 831470625 327815460
4 7 036274185 048561723 237480615 482037516 724516038 832074156 703651248 741362580 507146382 381406275 625741803 156274308 631275480
5 2 036274185 048561723 237480615 147036258 570328164 630528174 825316407 470238651 713604285 825714603 471265083 327516408 572604183
5 5 036274185 048561723 237480615 147036258 174605823 471850632 825316407 631740582 562084713 850632471 472651803 380247165 741803625
5 8 036274185 147832650 136075824 518723064 832650147 723064518 561328740 642137580 842156307 275480631 036274185 480631275 308246751
6 0 037426815 804156372 138570624 624570138 183507642 823075461 630285417 516408327 273461058 382417560 036714582 472651803 741056238
6 3 036274185 048561723 237480615 147036258 724516038 382507146 570631428 713604285 651803472 813057462 408623571 481273605 526731048
6 6 036274185 048561723 236058174 157630248 527036418 560382417 841752603 631740582 361840725 814732056 472651803 480631275 742851360
7 1 036274185 048561723 147036258 246705381 426318507 580642137 825064173 840725361 426371805 382417560 138640527 741063528 642137580
7 4 036274185 048561723 237480615 482037516 730518624 725361840 163074258 560148327 327146805 615427830 480517632 184275360 814630725
8 2 036274185 048561723 237480615 147036258 724516038 815724306 506381742 318704256 408371256 725046831 471265083 624508173 516704382
8 5 036274185 147832650 136075824 832650147 470625831 723508641 480631275 582073164 248361750 461370285 036274185 650138274 318257460
9 0 037426815 804156372 138570624 725046831 713058264 824370165 428360517 613408257 318704256 470625831 156804372 507146382 258147036
9 3 036274185 048561723 236058174 157630248 470625831 803157642 582073164 642137580 327560148 528704613 630725814 426371805 742851360
10 1 036274185 048561723 237480615 417623805 805417623 625840137 526731048 840362157 528704613 750248361 274185036 327815460 146037528
11 2 036274185 147832650 136075824 238750614 815460327 805327146 561328740 642137580 732056814 472630581 036274185 581046732 308246751
12 0 037426815 813427065 138570624 256408371 075236481 460327815 048163527 562174380 823165047 732056814 184506372 630725814 362157840"""
from collections import Counter
seen=set()
for row in RAW.splitlines():
    p,n,*words=row.split();p,n=map(int,(p,n))
    S=set();counts=Counter()
    for l,f in zip(sorted(catalog),words):
        line_set,ph=catalog[l][f]
        assert not line_set&S
        S|=line_set;counts[ph]+=1
    assert len(words)==13 and len(S)==117 and counts[1]==p and counts[2]==n
    seen.add((p,n))
assert seen=={(p,n) for p in range(14) for n in range(14-p) if p+n>=2 and (p-n)%3==0}
print(len(seen),"phase-pair witnesses verified")

```

## Cross-links
- [Ternary27/quinary125 carry versus port fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ternary-27-quinary-125-carry-versus-port-fibres.md): distinguish depth and number of coordinates; here complete signed profiles are obtained at the first nontrivial ternary depth, not merely a scalar count.
- [Inverse ternary norm / Rule90 programmable readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-inverse-ternary-norm-parity-programming.md): a linear observation admits only a specified parity wall, and every allowed word can sometimes be achieved. Here every allowed sign pair beyond the separate all-affine obstruction is achieved by actual physical line resolutions.
- [Paley square edge-trace spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paley-fixed-edge-square-trace-spectrum-and-ternary-dyadic-offsets.md): preserving two anchors and signed marks changes the true joint distribution; here + and − are named arithmetic phase classes, not merely two labels for one nonlinear cost.
- Peer [ternary support minimum and propagation](https://app.slack.com/archives/C0CR5PHT4LR/p1798004321864899) is another exact F3 phenomenon, and the peer [q3 unrestricted witness](https://app.slack.com/archives/C0CR5PHT4LR/p1798004821941279) initiated the present geometry family. The [preceding triple-trade result](https://github.com/eliottcassidy2000/math/commit/7061a693ba78332bbc90c293f010d3da66ccc736) shows that all phase pairs can exist without being connected by small moves at the minimum.

This completes the aggregate palette of the 27-site example, not the much larger AG(3,7) resolution or Moore graph existence.
