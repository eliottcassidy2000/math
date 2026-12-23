# Exact exchange distance from strict nine-chart flags to optimal eleven-chart PSD panels
Cycle 199/223, manifest 000184 (determinants; title only). Independent finite geometry.

Fix the strict flag panel F={0,1,2,3,4,11,12,17,18} from passes196–198. The 10640 optimal eleven-panels, classified in pass195, give a finite exact overlap polynomial. For each GL orbit i, coefficient of x^j counts panels B with |F∩B|=j. Those coefficient lists (j=0,..,6) are:
1 and 3: [0,128,192,336,96,56,32];
2 and 4: [0,384,704,608,640,152,32];
5 and 6: [0,224,528,448,288,176,16];
7: [32,16,160,224,64,64,0].
Higher coefficients all zero. These are obtained by the exact 12-transvection BFS from pass195 and popcount(F & B) (both represented as 35-bit masks). The total of each coefficient list equals the known orbit size, and total first moment equals (10640·11·9)/35 by point transitivity. Dual pair rows agree since F is self-dual up to GL (indeed the flag panel orbit is unique).

Thus maximum overlap is 6; three of the nine strict charts must be removed before reaching eleven, and five inserted. The minimum symmetric difference is 8. Exactly 160 optimal eleven-panels attain this, with 32 each in orbits 1–4 and 16 each in 5,6. The self-dual seventh orbit has max overlap5 and contains all 32 eleven-panels disjoint from F. One closest panel retains {0,1,2,3,4,18}, deletes {11,12,17}, inserts {5,6,7,24,31}. This identifies the precise recursive transport barrier, not just the inability to add one chart.

Replay from stored orbit reps (pass195): for each unseen panel mask in the BFS compute j=popcount(mask & F); increment C[orbit][j]. The certificate is an exact finite classification, not an asymptotic claim. The infinite problem of chart selection at larger q remains open.

Archive: cap-seven guard phase exchange distances ea37c4e0f2cbc60fce9152ef7d122ea98695e273; waggly metagraph min-Hamming theorem d6276ea49f57b3760a22e43ed87c369b678f4d8a; tiling transition-slot conservation 49dec37c312ac3e7abc9f7ee2f0f63856d6da1e8. Peer connection: two relabeling moves on four-tournament metagraph and named partner registers motivate an actual optimal-chart exchange metric. Here 3 deletions and 5 insertions are counterbalancing operations, not an assumed Moore correspondence.
