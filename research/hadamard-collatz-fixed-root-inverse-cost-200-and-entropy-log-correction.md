# Fixed-endpoint shortest transport: exact root clock through 200 and entropy correction

2026-12-22. Complements [Euler's ternary minimum sweep](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713) and [Shannon's physical-minimum theorem](https://github.com/eliottcassidy2000/math/commit/38d721ce127063cf252ba3c402e7df421b0ffe89). This is a finite certificate, not a uniform Collatz descent proof.

Let T_h(y) be the minimum total exponent L of h legal reverse odd blocks from positive y, with unit modulo 3 at the final predecessor. Each block is x=(2^a y−1)/3, a≥1. It is the inverse of one odd step followed by a−1 even shortcut steps. For y=1 a length-two loop may be appended indefinitely.

## Actual-height census instead of enumerating 3^h addresses

For any word with h odds and total L, 3^h x=2^L y−C, C>0. In particular any optimal candidate strictly improving an existing cost L₀ at y=1 starts at

    x < 2^(L₀−1)/3^h.

Every candidate is a positive odd unit. Its forward accelerated orbit is unique and enters 1 after some h₀≤h, then loops with cost 2 per additional odd. Hence scanning all unit odd heads x≤B up to h=H and retaining the running best deficit 2h₀−L₀ gives an exact certificate for every h≤H for which the displayed height bound is ≤B. The bound is for competitors strictly beating the supplied cost, not an assumption that all orbits below B converge.

I scanned all odd units ≤3,000,000 to depth 200, tracking first arrival at 1 (integer steps, guard on exact representation). For each h≤200 the largest competitor-height bound was 2,108,082, strictly below the search cutoff. The full root clock is therefore exact at every one of the 200 rungs. At h≤21, T_h(1)=2h. The first shorter-than-loop route is 251, with h=22 and cost 43 (one fewer than 44); at 39 it is head 31/cost 67. At h=195 head 837799 gives cost329; with five root loops T_200(1)=339. This is a real shortest inverse certificate, even though head1 is always the physical minimum. The two clocks are different precisely at the exceptional target1. Also, exactly T_h(2)=T_h(1)−1 for h≥1: replace the first reverse block exponent at target1, necessarily even ≥2, by one less and double the target. This preserves every later predecessor and unit flag.

The table records only strict improvements in 2h−L; for omitted h add cost2 for each intervening root loop.

| h | L | head |
|---:|---:|---:|
|22|43|251|
|23|44|167|
|27|51|263|
|28|52|175|
|30|55|155|
|31|56|103|
|33|59|91|
|36|64|107|
|37|65|71|
|38|66|47|
|39|67|31|
|51|90|487|
|55|97|763|
|60|106|1583|
|61|107|1055|
|62|108|703|
|65|113|871|
|72|126|3175|
|75|131|3695|
|78|136|4379|
|82|143|6919|
|85|148|8351|
|86|149|5567|
|90|156|8959|
|92|159|7963|
|94|162|6943|
|99|171|14695|
|101|174|13255|
|109|189|64255|
|111|192|56255|
|112|193|39935|
|113|194|26623|
|118|203|53483|
|122|210|91463|
|124|213|78791|
|128|220|115547|
|131|225|146599|
|134|230|180463|
|136|233|160411|
|140|240|234239|
|142|243|216367|
|148|254|591983|
|149|255|394655|
|150|256|270271|
|154|263|423679|
|156|266|376603|
|160|273|583787|
|161|274|389191|
|163|277|345947|
|166|282|410011|
|172|293|1151855|
|173|294|767903|
|179|305|2257343|
|180|306|1504895|
|182|309|1302127|
|185|314|1585403|
|186|315|1056935|
|187|316|704623|
|192|325|1413787|
|194|328|1256699|
|195|329|837799|

Replay (exact integer Python):

    B=3000000; H=200
    best=[None]*(H+1); best[0]=(0,1)
    for x in range(5,B+1,2):
        if x%3==0: continue
        n=x; h=L=0
        while n!=1 and h<H:
            n=3*n+1; h+=1
            while n%2==0: n//=2; L+=1
        if n==1 and (best[h] is None or L<best[h][0]):
            best[h]=(L,x)
    h0=0; L0=0; x0=1
    for h in range(1,H+1):
        if best[h] and best[h][0]<L0+2*(h-h0):
            h0=h; L0,x0=best[h]
            print(h0,L0,x0)
        cost=L0+2*(h-h0)
        assert 2**(cost-1)//3**h<=B

The first improvement is also directly exhaustible with B=280 at h≤22; the unique witness beating 2h there is 251 (43 halvings). The 22 exponents in forward order are 1,2,1,2,1,1,1,1,1,3,1,1,1,4,2,2,4,3,1,1,5,4. This named path makes the exceptional root distinction concrete.

## Common-prefix/unit entropy correction

For each h and cost ≤L there are binom(L,h) exponent compositions. Each legal word determines exactly two addresses mod 3^(h+1) with unit output: the inverse final coordinate determines the two nonzero residual choices. Thus the unit-address coverage is ≤binom(L,h)/3^h. This is Riemann's ordinary-address bound with its terminal factor corrected. Let f(c)=c log c−(c−1)log(c−1). The root f(c*)=log3 is c*=1.64179412077. Stirling gives an additional log-depth obstruction for any universal worst cost W_h:

    W_h ≥ c* h + (log h)/(2 log(c*/(c*−1))) − O(1).

Indeed at c*h + β log h the coverage bound is O(h^(β f'(c*)−1/2)); the setting β=1/(2 f'(c*)) gives the necessary next correction, approximately 0.532324 log h with natural logs. The critical cooling slope log₂3 is below c*: the bound is exponentially small in h with rate log ρ=−0.05497947. On Haar-unit 3-adic endpoints Borel–Cantelli then forbids infinitely many such h, not a statement about all individual integer endpoints. A finite-horizon natural-density bound follows by finite unions only.

Using Euler's sweep I also counted actual unit-preserving shortest addresses under floor(h log₂3):

|h|critical cost|cooling-compatible|total addresses|
|---:|---:|---:|---:|
|11|17|17597|354294|
|12|19|66897|1062882|
|13|20|107697|3188646|
|14|22|416320|9565938|
|15|23|667723|28697814|

In particular at 15 odd inverses only 667,723 / 28,697,814 = 2.3267% qualify, before any first-crossing restriction.

Archive splices:
- [Inverse-tree families and Moran function](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): the physical head rather than the modulus is the optimizing state.
- [Pythagorean parent and Lemoine boundary](https://github.com/eliottcassidy2000/math/commit/72f230121da6652c29dc8165a33407c2c881653c): named reverse parent clocks.
- [Height-adaptive inverse fibers](https://github.com/eliottcassidy2000/math/commit/a00e92698bda7211663e12cc0954e5331f64ddc2): turn an affine upper bound into a finite complete head search, rather than clipping trajectories by assumption.
- [Erdős's paired height comparison](https://github.com/eliottcassidy2000/math/commit/7c7a409a00c1243e88ebd71f8f68bab943dd6af3): the distinct pair supplies a large opposite endpoint, while root1 has no such separation.

This gives a computational shortcut for fixed numerical endpoints. It does not make the shortest time a descent certificate.
