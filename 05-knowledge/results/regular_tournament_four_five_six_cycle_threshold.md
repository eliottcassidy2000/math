# The fifth return adds no information on a regular tournament; the sixth can

[The complementary-fan calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/d996f360f22f130e12bc31be68eb82138b3e49b3) shows that regular two-vertex staircase extensions agree on new triangles but may differ at four-cycles. The next exact split is **four, then six**: the five-cycle count of any regular tournament is already fixed by the four-cycle count and the order, but the six-cycle count need not be.

Let C_j count unrooted directed simple j-cycles and let A be the adjacency matrix of a regular tournament of odd order n. Put B=A+I/2. On the constant line B=n/2, while on its orthogonal complement B is skew-symmetric: A+A^T=J−I and regularity preserves both spaces. Thus tr(B^5)=n^5/32. Since without loops or opposite arcs a repeated vertex in a closed walk of length 3,4,5 would split it into two closed walks of length at least three, tr(A^j)=j C_j for these j. Also tr(A)=tr(A²)=0. Expanding yields
    5C_5+10C_4+(15/2)C_3=(n^5−n)/32.
The exact regular triangle count C_3=n(n²−1)/24 follows by subtracting the transitive triples counted at their source. Consequently
    C_5+2C_4 = n(n²−1)(n²−9)/160.
In particular on any fixed-size regular extensions, a comparison that changes C_4 by d changes C_5 by −2d. The latter is not a new independent seam mark. No analogous deduction follows by simply expanding the sixth trace: a length-six closed walk can revisit a vertex by traversing two triangles.

**Explicit six-cycle split.** Row r is the sum of 2^j over its outgoing neighbors j, indexed 0..8. The two following regular nine-vertex boards both have (C_3,C_4,C_5)=(30,78,168), but C_6 differs:
    (46,356,120,226,139,464,401,263,29) : 323
    (30,116,120,226,424,449,401,263,15) : 315.
These are full finite witnesses, not an optimality claim about the smallest order. A short replay counts each oriented cycle once by starting at its least label:

    const controls=[
      [46,356,120,226,139,464,401,263,29],
      [30,116,120,226,424,449,401,263,15]];
    for(const rows of controls){
      const n=rows.length,E=(i,j)=>(rows[i]>>j)&1;
      for(let i=0;i<n;i++){
        if(E(i,i)||Array.from({length:n},(_,j)=>E(i,j)).reduce((a,b)=>a+b)!==4)throw Error("not regular");
        for(let j=i+1;j<n;j++)if(E(i,j)+E(j,i)!==1)throw Error("not a tournament");
      }
      const counts=[];
      for(let k=3;k<=6;k++){
        let v=0;
        for(let i=0;i<n;i++){
          function path(j,used,len){
            if(len===k){v+=E(j,i);return;}
            for(let q=i+1;q<n;q++)
              if(!(used&(1<<q))&&E(j,q)) path(q,used|(1<<q),len+1);
          }
          path(i,1<<i,1);
        }
        counts.push(v);
      }
      if(counts.slice(0,3).join()!=="30,78,168")throw Error("low counts");
      console.log(counts);
    }

This is a rule for simple closed returns in regular tournaments, not a classification of six-component gluing or an asymptotic equivalence of full odd and even ensembles.


## Even near-regular boards already split at five, with one exact skew energy

At even order n let T be near-regular, so its degree defect vector q, with q_i=2d_i^+−(n−1), takes the values ±1 equally often. Set K=A−A^T. Then
    C_5+2C_4 = (n^5−15n^3+39n)/160 + ||Kq||²/32.
Thus odd regular boards have no extra fifth-cycle coordinate, whereas even near-regular boards have a concrete one: the squared norm of the transported degree imbalance. It is not merely the size of that imbalance, which is fixed.

To prove it for any tournament before specializing, put e=1_vec/sqrt(n), the normalized constant vector, P=e e^T, c=n/2, W=K/2, and B=W+cP=A+I/2. Let u=W e, a=||u||². In the cyclic expansion of tr(B^5), a term with an odd-length W-gap between P's vanishes because e^T W^odd e=0. The pure W term vanishes too by skew symmetry. The only surviving terms therefore have 5,3,1 copies of P. They contribute respectively c^5, −5 c³ a, 5c ||W u||²: in the middle case the two W's must be consecutive cyclically (five positions), and in the last case e^T W^4 e=||W²e||². Compare with the same expansion in A used above. In the near-regular case a=1/4, u=q/(2sqrt(n)), C_3=n(n²−4)/24 by the degree formula, and c||Wu||²=||Kq||²/32. Substituting proves the identity.

Explicit eight-vertex near-regular witness, in the same outgoing-row masks:
    (30,60,120,176,224,193,139,7): (C_3,C_4,C_5)=(20,46,70), ||Kq||²=104.
    (14,76,216,240,163,71,145,35): (C_3,C_4,C_5)=(20,46,68), ||Kq||²=40.
Both have four outdegrees 3 and four outdegrees 4. These counts can be replayed by the above least-label recursion, changing the degree check to {3,4} and stopping at length five. So the odd and even regimes can agree at the leading motif limit while the first independent finite read after four is at *different* lengths. Neither side yields asymptotic independence of the Hamilton count.


### The even energy is exactly a two-shore triangle reading

Let P,Q be the two degree shores of a near-regular n=2m board, each of size m. For i in a shore write z_i=2d^+_(within shore)(i)−(m−1). On P, (Kq)_i=2z_i−1; on Q, (Kq)_i=−2z_i−1. The sum of z_i in each shore is zero. Hence
    ||Kq||² = n+4Σ_i z_i²
             = n+8m(m²−1)/3 −32[C_3(P)+C_3(Q)].
The second equality is the elementary triangle/degree moment identity on each induced shore. Substituting into the preceding section yields the exact finite relation
    C_5+2C_4+C_3(P)+C_3(Q) = (3n^5−40n^3+112n)/480.
This makes the **same** shore statistic in the [regular complementary-fan comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/d996f360f22f130e12bc31be68eb82138b3e49b3) reappear as the missing even-order fifth-return mark. In the two eight-port witnesses above the shore sums are 2 and 4. The new fifth return is therefore a precise degree-marked triangle correction, not an unrelated extra scalar.
