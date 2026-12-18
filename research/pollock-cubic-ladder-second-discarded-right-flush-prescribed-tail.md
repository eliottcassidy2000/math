# The second discarded translate clears the cubic ladder's inherited holes

The [left cubic rescaling patch](https://github.com/eliottcassidy2000/math/blob/bf6cc4b91258fc076d301385b43de114b3069666/research/pollock-cubic-rescaling-patch-loglog-exceptions.md) leaves O(log log X) misses by transporting a fixed finite set at the right edge of each hole. The second discarded translate at the preceding scale removes that last defect. With a certified seed and the prior growth hypotheses, the **same distinct-index ladder now covers a final ray**, with no additional slots and total index O(N^(1/3)). The number of slots still grows, as log log N / log(3/2)+O(1). This result concerns the ladder itself; a different [fixed-slot approach](https://github.com/eliottcassidy2000/math/blob/3807a66507200de9bdb413e8b253859ca38465b0/research/pollock-thirteen-distinct-fixed-moment-singleton-cubic-interval.md) already gives prescribed tails with a larger fixed chart.

## Right-edge patch by keeping the address two past the old cap

Write I_j=[C_j,C_j+L_j) with cap H_j, using the original convention C_j=C_(j−1)+F(H_(j−1)+1). Put g=H_(j−2), h=H_(j−1), H=H_j, and q(x)=F(x+1)−F(x). The unfilled gap after I_j ends at E_j=C_j+F(H+1), not included. Use the new block

    T_j = I_(j−2) + F(h+2) + F(H+1).

Its start is E_j−W_j, where the exact right overlap is

    W_j = F(g+1)−q(h+1)
        = G_(j−2)−δ_(j−1)−[q(h+1)−q(h)],
    G_i=F(H_i+1)−L_i,
    δ_(j−1)=q(h)−L_(j−2).

Indeed E_j−start(T_j)=C_j−C_(j−2)−F(h+2)=F(g+1)+F(h+1)−F(h+2). Both appended indices exceed g, are unequal for large j and do not exceed H+1, so the new block uses the same stage number of distinct slots and fits the same cap as the first-discarded repair.

For F with positive cubic leading coefficient, L_i=F(H_i)−G_(i−1), hence G_i=q(H_i)+G_(i−1). Consequently G_(j−2) is of order g². The two subtracted quantities are O(h), while h is of order g^(3/2). Therefore W_j is positive, tends to infinity like g², and is smaller than L_(j−2), which has order g³. So T_j crosses E_j and covers the last W_j entries of the gap.

## Why this washes out the finite inherited defect

Use the previous left patch to fill the short initial gap and the first discarded block to fill the next interval. The [right translation of the previous repaired hole](https://github.com/eliottcassidy2000/math/blob/c866057b0579c7b24a0155f41f47c9f7a6773f23/research/weil-pollock-octahedral-discarded-branch-gap-repair.md) then covers the rest, except for copies of any old defects. This copy translates both the defect and its right endpoint by F(H+1), so the distances from the new right endpoint are the same named integers as before. At some fixed starting stage, the defect therefore has a finite maximum right distance D. At each subsequent stage there are no new defects on the left, and T_j removes all transported points of distance at most W_j. Once W_j≥D, the inherited set is empty, and it stays empty. This is a cover by explicit usable blocks, not an inference from cumulative density.

Under the cubic cap growth H_j≈H_(j−1)^(3/2), all these representations have total index O(H_j)=O(N^(1/3)) on stage j. The number of stages is log log N / log(3/2)+O(1), and the construction uses exactly the original stage slot count. For the illustrative 444-output toy recurrence, W₆=803731 and W₈=570410357979; by rung eight this exceeds the entire original gap at rung five. This check illustrates the recurrence only; the physical seed must be certified separately.

## Other Pollock families

The right endpoint identity uses just the forward difference and unit shifts, so it works unchanged for a rational-centered cubic on its affine integer lattice. The only nontrivial rescaling is the old left patch, where one chooses an integer d≥2 with (d−1)ρ integral on the shifted lattice ρ+Z. That patch is already available for the five figurate cubics. To obtain suitable actual seeds, take the construction with [13 distinct terms in a common cubic-length height band](https://github.com/eliottcassidy2000/math/blob/3807a66507200de9bdb413e8b253859ca38465b0/research/pollock-thirteen-distinct-fixed-moment-singleton-cubic-interval.md). The bounded phase-chart changes shift endpoints only by O(H₀²); their consecutive residue progressions therefore overlap on one common cubic-length interval with cap O(H₀). With a sufficiently large cap, trim to a quadratic length just below the next cap threshold at roughly twice the old cap. This makes the first expansion genuinely grow, after which the usual cubic recurrence applies. The entire construction still uses a growing budget; none of the five- or seven-term targets follows.

## Exact replay for the octahedral toy seed

~~~js
const F=n=>(2n*n*n*n+n)/3n,q=n=>2n*n*n+2n*n+1n;
function cap(L){let lo=0n,hi=1n;while(q(hi)<=L)hi*=2n;
 while(hi-lo>1n){const md=(lo+hi)/2n;if(q(md)<=L)lo=md;else hi=md;}return lo+1n;}
const H=[8n],L=[444n],C=[41n],G=[F(9n)-444n];
for(let j=1;j<=12;j++){
 H.push(cap(L[j-1]));C.push(C[j-1]+F(H[j-1]+1n));L.push(F(H[j])-G[j-1]);G.push(F(H[j]+1n)-L[j]);
 if(j<2)continue;
 const h=H[j-1],g=H[j-2],t=H[j],W=F(g+1n)-q(h+1n),delta=q(t)-L[j-1];
 const B=C[j]+L[j]-1n,E=C[j]+F(t+1n);
 const left=C[j-2]+F(2n*h)+F(t-7n),right=C[j-2]+F(h+2n)+F(t+1n);
 if(E-right!==W||W!==G[j-2]-(q(h)-L[j-2])-(q(h+1n)-q(h)))throw Error("right seam");
 if(h+2n>t+1n||h+2n<=g||h+2n>=t+1n)throw Error("wrong cap");
 if(j>=6&&(left>B+1n||left+L[j-2]-1n<B+delta||W<=0n||W>=L[j-2]))throw Error("coverage");
 if(j<=9)console.log([j,t.toString(),W.toString(),G[j-1].toString(),j>=6?(W>=G[5]):null]);
}
~~~
