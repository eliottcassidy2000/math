# A one-cell Gauss cap opens a square-root gap in its Chan–Pak readout

Use the [chord–arc hook compiler](./chord-gauss-young-chan-pak-hook-nine-fourths.md), with a fixed positive integer radius R≥3. Allow any Young diagram between the chord staircase i+j≤R and the disk i²+j²≤R², all in the positive quadrant. This permits adaptive choices of cap cells, not only the full circular cap. The least positive change from the chord tournament is nevertheless exactly

    Δ_min = (4^floor((R−1)/2) + 4^ceil((R−1)/2) − 2)/3.

Every nonempty admissible cap contains a first cell (i,j) with i+j=R+1. Adding that cell makes a hook of length one (weight 2) and increments the length of each old hook in its row and column. In the row the old odd hook lengths are 1,3,...,2j−3. Changing length 1 to 2 costs zero (both weights equal 2); changing any larger h to h+1 costs 2^(h−1). Hence the row charge is (4^(j−1)−4)/3 and the column charge is (4^(i−1)−4)/3. Adding the new cell contributes 2, giving (4^(i−1)+4^(j−1)−2)/3.

The weight is nondecreasing in hook length, so later additions cannot cancel this charge. The expression is minimized when i,j are as equal as possible. This center or near-center cell belongs to the disk for every R≥3, and by itself extends the chord to a Young diagram. Thus the minimum is attained.

Equivalently the optimal cost is (2^R−2)/3 for odd R and (5·2^(R−2)−2)/3 for even R. Since H_ch=(4^R+6R−1)/9, the fixed-radius readout has an initial gap of order √H_ch, even though its unweighted lattice count changes by just one cell. This is a sharp restriction on the nested Young-diagram compiler, not a new gap in the unrestricted Chan–Pak conjecture. To target a specified odd number one must allow an exchange of cells or a different spine, rather than relying on a finer estimate of the cap area.
