# The row-238 rephased fence cannot use cap 599

The [exact fractional threshold](./gilbreath-row238-prime-fence-exact-fractional-thresholds.md) is 599, but an actual one-residue-per-prime fence needs a new prime at least **601**. The [integral upper bound 691](./euler-gilbreath-row238-variable-intercept-fence-cap691.md) is unchanged. One binary decision suffices to separate the integer model from the fractional model.

## The cut

At prime 47, distinguish whether the chosen class is **hole offset 18 mod 47**. This is offset notation, so it means the *intercept* is −18 mod 47, not +18. The nonselection branch includes leaving prime 47 unused. Every integral fence is in one of these branches. Within either branch, give every one of the 515 rigid-wheel holes a nonnegative integer weight. If the sum of the branch's primewise maximum allowed covered weights, with four free singleton channels included, is less than the total weight, the branch cannot cover all holes.

| Domain at 47 | Weight total | Capacity upper bound |
| --- | ---: | ---: |
| All safe residues except 18 | 100000 | 99524 |
| Only residue 18 | 99998 | 99652 |

Different weights in the two rows are essential to the method. A fair mixture is not a legal branch choice: the parent problem allows positive weight simultaneously on both kinds of residue. In fact neither branch is even fractionally feasible with its restricted domain. The general transfer from the [marked-observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is to expose **one named phase**, then permit the measuring functional to depend on that revealed phase. This is not a better common-weight certificate.

The result concerns the finite synthetic row-238 adjacency fence, with nine rigid old primes and seven rephasable old primes under the conventions of the cited notes. The four large old primes can each cover at most one hole. The original fixed-intercept problem is different. No simultaneous primality, actual-prime adjacency, or conclusion about infinite Gilbreath follows.

## Exact replay

Use `Q, base, x, rigid, prime` from the [cap-691 verifier](./euler-gilbreath-row238-variable-intercept-fence-cap691.md). The two integers per weight are encoded jointly as two base-36 characters, in increasing hole-offset order. No solver is needed for verification.

```python
no = """
3967855x00002f08apc86hd000006r5m5w4rd000aj0000b18j003j79003vbv00a5002m00006g006e5v74004w7p94006k9j00
8u00004f000077004i80ahbg000017000m001e007x004gce6r002y3saa00005i0000006t2k008e8f00000000949p6g8l008l
8b4c2j0000c22f5c4j001r00009q0048azbq68axcmaj00004k007a8f9w0000bc6f9o008g5x007f8bazb056a253000000008l
0052009aasbkcb7m7t21bp85bj84an00bqbw00b300007q002m008q968l004c00000012c3ab009k8kamas9w008m00bv8eclak
bx558200at76008w00crd03u00d04c9t8m00008w4nas002gd00074d01w8w0000c8cm7g008o00d000aw900000a3d0bg009a00
axa000c7bm00008o00bh7i8dbt7u5k6f0000007oa4d0000048ak00804m8mab624ya1az9n585vbg00d0ax9r00bg009x007sb1
b4bj8t2y0ub82u00717b777a7487d0000000amd0b0004x00af004l9b006w5j005200c1612z008j003a007h8l007u7j009i4g
00aj8900bz0000001e7h4s4z8ja2bm809h63309e0000007b006m8g93000i000000ah2000008j9f000091ab00908y9z007149
9w008h3n00cl2x7zd0ac005r00asau8y8w0000apa6007l7ib48qbh00az0000ac00bnaf7b9g008k00ax5m00007fa01ta1919a
75ag003y0000ak8saw66003r8fbe00aj0079006h8s1q8caf585k6500006p7q7x00004o43009vai4j7d0000008e009aaw989u
00723u3q7c1l9v4t4j0098005r61a0
"""
yes = """
3v7j00540000254s8hak2tbw8o0067004h5t9j00al00009v8k004w35003uaz0098004h00008n005q607u002q9l8v005m9l00
bm1z006800005a005f61aq940000000050001t00b3004caj7r00005ma300005r0000006k1c004t6t000000006z8p728c00bn
9t635waf0057285d32004w00007j004ibpca63a0bkab3k00175i8jaran0000b48r9b00as7i0092azbo5m5l9h3g0000000091
006h008dbvb0cd3w5i6qc77tax6rb800c76a9q9v000000003d006haab2008x00000097apab83boac8x9aa4008j00cd74bacg
82889e009iba006o00cgaw9600cg75asal00009t84al005500009bcg475k0000cgat4a008m00cg00bvcg00007vcgbz004300
77ah00cgam00006w00bfbg9hb467ac8800000072cgcg000035cg008e557wau9d007sae906u5rcb00cgbv00009t00az0049c6
5x009m7q2uba45006y6n8l5x555gcg0000007fcgbl8x5l009r0039c900a95v210000bg5s2o007j004f008y9a00618100ad9g
006z6x7ebh00000033008r7w4u8lcd667gcg266y0000009p009j9d9h003t000000a7000000700000008g7o006y7o8c008v00
7a00794s00c97x9xcgbi007w009hb67sam0000bt5i006g6eb99fb900a100008v00008d8e8y004l00bi7l000095783sbd79an
7i9q003x00009o8ua85k72516m6e009a007h0095873c6pbz814m8u00006n77ap005b710000ba9l7s5q00004295008kad7ib8
008c5l5n8q2u933p5k0061006k5y8t
"""
U = [u for u in range(0,4483,2) if u not in Q
     and all((x+u)%p for p in rigid)]
P = {p for p in range(2,600) if prime(p) and p not in base} | {61,71,809}
assert len(U) == 515 and len(P) == 100
assert 18 not in {q%47 for q in Q}
def check(s, select):
    s = ''.join(s.split())
    assert len(s)==2*len(U)
    W = [int(s[i:i+2],36) for i in range(0,len(s),2)]
    total = 4*max(W)
    for p in P:
        mass = [0]*p
        for u,w in zip(U,W):
            mass[u%p] += w
        ok = set(range(p)) - {q%p for q in Q}
        if p == 47:
            ok = (ok & {18}) if select else (ok - {18})
        total += max([mass[r] for r in ok] + [0])
    return sum(W), total
assert check(no,False) == (100000,99524)
assert check(yes,True) == (99998,99652)
```

The next test is to branch under cap 601. At each search leaf, the same verifier takes the surviving residue domains and a fresh exact weight vector. To bound the necessary tree depth without finding the full tree, seek a feasible fractional witness in both sides of each candidate first split.
