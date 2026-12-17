# Sharp full-projection CRT triangles at every dyadic grid size

Extend the [sharp sixteen-grid example](https://github.com/eliottcassidy2000/abstract-structures/blob/82a1788cb04892b1b3cf35dc7863ea777b82fb1c/research/lonely-runner-triangular-crt-clock-full-projections-no-common-lift.md). For a dyadic N≥16, let p<q<r be the first three primes strictly above N. Among triangles of distinct odd prime keys with three single open unit phase windows, the minimum largest clock denominator for full individual projections but no coherent speed is **qr**. These are denominators in the same clock normalization as the sixteen-grid example (physical time 2/(NM)). The result is about prescribed bad pairs for one common speed, not about the existence of a lonely runner time in general.

## Physical model and the lower bound

For an edge with denominator M=ab, use t=2/(NM) and speed v=1+Nz. Put x=2z modulo M. On the shifts t+k/N, the phase (Nx+2)/M lying in (c,c+1) spoils exactly the shifts −c and −c−1. The phase prescriptions are therefore literal clocks on the same speed; any integer residue modulo the product of the three odd primes lifts to x=2z with v positive.

An open unit window contains at most ceil(ab/N) eligible x residues, either counting a single interval or its circular translate. If the smallest prime a≤N−1, take its edge to the next prime b. If a≤N−3 then
(b)(N−a)≥(a+2)(N−a)>N, as the minimum of the latter concave quadratic on [3,N−3] comes at an endpoint. If a=N−1, then b≥N+1 and the same strict inequality holds. In either case ceil(ab/N)<b, so that clock cannot project onto the whole b-key. Thus all three primes must exceed N and the largest denominator is at least qr.

## Sharpness by bounding the carry packets

Use window (0,1) on both pq and qr. Their residues a and b sit in consecutive initial intervals, with 0≤a<pq/N and 0≤b<qr/N. To join them, b−a=dq for an integer d. Let y be the resulting projection mod pr. For a fixed d, the allowed a values are an integer interval (possibly empty), and y≡a+C_d mod pr where C_d≡0 mod p and C_d≡dq mod r. The join therefore projects to a union of circular intervals, one per carry d. Each has at most ceil(pq/N) residues, no longer than ceil(pr/N).

By [Bertrand's theorem](https://users.renyi.hu/~p_erdos/1932-01.pdf), p<2N and r<8N, so −1≤d≤7. Each projected interval intersects at most three pr phase windows: four touched windows would require containing the two entire intervening windows plus at least one point on either side. Every open window contains at least floor(pr/N)−1 integer residues; this makes four impossible when floor(pr/N)≥3. This argument also works across the circular wrap. Thus at most 27 of the N windows on pr meet the projection. For N≥32 some window is missed. At N=16 the cited example gives c=1 with p,q,r=17,19,23.

Every chosen clock window projects onto both primes: for the edge a<b with a>N, even the lower bound floor(ab/N)−1 is at least b. Its residues are consecutive cyclically, hence surject onto each factor. In particular every two clocks share a compatible key. Nevertheless the missed third window forbids a coherent choice around the triangle.

If safe anchors are wanted, choose any N−2 distinct positive integers j strictly between qr/(2N) and pq/4 and use speeds Nj. Then all anchor distances are 2j/M>1/N and <1/2 for every clock, on every shift. For N≥32 the interval has length q(p/4−r/(2N))>q(N/4−4)>N. For N=16 one can choose j=17,…,30. These anchors do not assert that the prescribed remaining speed blocks or clears all shifts.

At N=32, p,q,r=(37,41,43), the minimum largest denominator is 1763. The pq/qr join projects to 70 residues of pr and hits only three phase windows; c=1 is missed. The coarse universal bound 27 is a carry-count upper bound, not claimed sharp.

## Exact finite control

    def check(N,p,q,r):
        def window(M,c):
            lo = max(0,(c*M-2)//N+1)
            hi = min(M-1,((c+1)*M-3)//N)
            return range(lo,hi+1)
        B = set(window(q*r,0))
        reachable = {(a+p*q*k)%(p*r) for a in window(p*q,0)
                     for k in range(r) if (a+p*q*k)%(q*r) in B}
        empty = [c for c in range(N) if all(y not in reachable
                                           for y in window(p*r,c))]
        return len(reachable),len(empty),empty[0]
    assert check(16,17,19,23) == (32,13,1)
    assert check(32,37,41,43) == (70,29,1)
    assert check(64,67,71,73) == (89,59,1)

The small-clock cutoff generalizes because the arithmetic join retains the *number and positions of the carry packets*, not only separate CRT projections. No independence assumption is used.
