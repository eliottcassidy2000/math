# Private pentagon sites have a two-site cap in fully pinched cubic components

2026-12-22. Work in the fully pinched simple triangle-free cubic module graph H of the reduced degree-nine Erdős 151 setting, with the actual four high neighbors, four named three-page closing arms (possibly duplicate), and one extra center. Use the named-return convention from [radius zero](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6), and [mixed square-cluster three-incidence bound](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624). This is a necessary physical condition, not an exclusion of arbitrary cubic graphs or a proof of #151.

Call a vertex P-private when it is on exactly one pentagon and on no square. Every pentagon has at most two P-private vertices. If two are adjacent, **all three other vertices are on squares**. In particular, in a square-disjoint pentagon its P-private sites form an independent set (a circular Zeckendorf constraint).

## The forced opposite center

Write the pentagon vertices v_j and edges e_j=v_j v_{j+1}, with spoke s_j (the third edge at v_j); indices mod 5. For a P-private v_j, look at the two named returns from s_j starting at v_j, through e_{j-1} and e_j. A high return would give a square through v_j; a known low return gives a triangle, a square through v_j, or a pentagon through s_j, by the endpoint argument in radius zero. All are impossible. No duplicated closing arm is available since any duplication at s_j would put s_j in a square. The two returns therefore use its sole extra center x.

The length-two middle paths through the two different first edges at v_j cannot end at the same endpoint of x, since that creates a square through v_j. The distinct endpoints, joined by x, make a pentagon through v_j (the paths cannot identify internal and terminal sites without a triangle or immediate repeated edge). By uniqueness it is the original pentagon. In particular x=e_{j+2}, and both middle paths run along the pentagon.

Take b_i=0 if actual matching at e_i matches its two neighboring pentagon edges and the two spokes, b_i=1 otherwise. The opposite first step and actual second step along each of these paths require b_{j-2}=b_{j-1}=b_j=b_{j+1}=0.

## Adjacent-private obstruction

Suppose v_j and v_{j+1} are P-private. We claim x=e_{j+2} lies on a square. Otherwise there are four distinct known closing labels at x; s_j is its unique extra center, since the physical adjacency is reciprocal and s_j,x are neither high-face neighbors nor any actual known low pair.

Now start the return from x through e_{j+1}. Since b_{j+1}=0, the opposite matching routes onto s_{j+1}. The actual step on this spoke then reaches an edge y incident with the exterior endpoint w of s_{j+1}. It cannot return to s_j: such an incidence of s_j and s_{j+1} makes a triangle using e_j. It cannot be x itself, or a high-face neighbor of x: these would give a triangle or square using v_{j+1}.

If y is a known low neighbor of x, there is a closing connector from an endpoint of x to an endpoint of y. Set a=v_{j+2}, b=v_{j+3}, v=v_{j+1}, y=wz. The connector can be aw, az, bw, bz. These produce respectively a triangle a-v-w, a square a-v-w-z, a square a-v-w-b, or a pentagon a-v-w-z-b. Any coincidence shortening such a walk gives a triangle or an already excluded high-face contact. In each case the cycle contains v, and the pentagon uses its spoke, so every possibility contradicts v being P-private. There is no remaining ordinary low slot and the only extra center s_j is unavailable. Thus x must actually lie on a square. By reflection the same argument at v_{j+1} forces e_{j+3} onto a square. The remaining three vertices v_{j+2},v_{j+3},v_{j+4} are consequently all square-covered.

Any three vertices of a 5-cycle include adjacent ones; these would force the other three vertices square-covered. Thus at most two are P-private. This argument identifies the actual conflicting reciprocal center, rather than counting global available slots.

## Mixed cover consequence

Let S,T,c,Q,I,Y have the usual meanings: number of squares, pentagons, square clusters, square-covered vertices, pentagon incidences on square-covered vertices, and repeated pentagon incidences off the square shore. Let P,R count vertices off the square shore with respectively one and at least two pentagon memberships. Every off-square vertex belongs to a pentagon by radius zero. Hence P<=2T, R<=Y, and
```
5T - I = P+R+Y <= 2T+2Y,
Y >= max(0,ceil((3T-I)/2)).
```
Combining Q<=2S+2c and I>=3c with N=Q+5T-I-Y gives
```
N <= 2S + 5T - max(c,ceil((3T-c)/2)).
```
Indeed I+max(0,ceil((3T-I)/2)) is nondecreasing in integer I, so substitute I=3c. This improves the previous bound whenever T>c and is strict by a growing amount in a pentagon-rich component. More information is retained by the unspecialized Y bound if actual I is known.

A convenient necessary local three-label bank has each pentagon site labelled P (private), R (repeated off-square), or Q (square-covered). There are just 157 allowed words among 243: no P (32), one P (80), two nonadjacent P (40), or two adjacent P with all others Q (5). On pentagons disjoint from squares only eleven P masks survive, the independence complex of C5; the weighted enumerator is 1+5z+5z². These are necessary masks, not claims of realizability.

Archive mechanisms: [March S85 Zeckendorf path and tournament cycle-conflict independence polynomial](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc) transfers the forbidden-neighbor language from path to cycle; [March S89c domino-support cancellation](https://github.com/eliottcassidy2000/math/commit/7a64d7ed0905b7da8e4b7f19a75258dd5045d198) suggests distinguishing adjacent masks from nonadjacent masks, exactly the adjacent-P exceptional branch here; [March S79 outer pentagon/inner pentagram Petersen double-five](https://github.com/eliottcassidy2000/math/commit/63c2393c477079a2888ee62fe10928ef43b5e6ee) suggests keeping opposite edges and spokes named, which is what forces the reciprocal-center step.
