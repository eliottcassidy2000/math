# Erdős #7: six secondary signatures remain on the wide leaf

**Proved, restricted.** On the wide two-25 placement, the [preceding pure-tail and scalar-refund proof](erdos7_pure_tail_rectangle_and_scalar_credits_erdos_20261210.md) leaves nine signatures of the cut pair 875/1225, with 1,692 normalized address pairs. Two targeted marked-bank replays close three more signatures. Only indices **16, 17, 18, 22, 23, 24** remain, with **992** pairs. This does not certify any of those addresses can extend to a cover. The eight narrow 175 placements remain open, as does [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Two replays, same scalar and smooth estimates

Use the older order \(u,c,h,d,r\) and the same actual-board pure-tail credit, \(1/147000\) for each of these three signatures. Keep all the scalar lower refunds from the preceding note. Their deleted scalar modes at indices 3–6, and the numbers of physical address pairs, are:
\[
\begin{array}{c|r|c}
\text{signature} & \text{pairs} & \text{deleted scalar modes}\\\hline
8 & 300 & (4,0,0,8)\\
9 & 300 & (5,0,0,7)\\
20 & 100 & (5,0,0,6)
\end{array}
\]

For the three signatures take the componentwise minimum of each exclusive-row bank. Use those two mixtures in the exact integer clipped replay through prime 401. It gives a saving of \(4529608815388219376700/10^{24}\). This closes 8 and 20. The actual exclusive banks of signature 9 by themselves give \(4627268805046443135356/10^{24}\) at the same cutoff, closing it too. All three margins are greater than \(34/10^6\) in absolute Haar units. There is no altered distortion or unverified extrapolation. The bank minima are lower submixtures; the hinge loss is nonnegative pointwise for every allocation, so submixtures give lower bounds even after minimizing over allocations.

## Compact replay

Use `keys` from the [original 25 signatures](erdos7_eleven_atom_secondary_mixed_floor_erdos_20261210.md), and `calc, Clip, tracked` from the [immutable replay](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md). The only new computation before the exact comparisons is the two calls to `Clip.replay`.

~~~js
const targetedKeys=[8,9,20].map(i=>[...keys][i]);
const banks=targetedKeys.map(([k])=>k.split(";").slice(1).map(s=>s.split(",").map(Number)));
const common=banks[0].map((r,j)=>r.map((x,i)=>Math.min(...banks.map(b=>b[j][i]))));
const make=b=>[Array(12).fill(0),...b].map(v=>v.join(",")).join(";");
const replay=b=>Clip.replay(Clip.table,300,330,0n,0n,true,401,tracked,3,calc(make(b)).slice(1)).total;
const save=replay(common), single=replay(banks[1]);
if(save!==4529608815388219376700n||single!==4627268805046443135356n)throw Error("saving");
const rows=[45,54,9,135,120,20,80,24,4,20,6,1], W=10n**24n;
const t=999343206236378259948165n;
const credit=[138901251042335767778051n,1197969201175761512267569n,
             3481071753582687108845460n,519448433648433712928318n];
const F=(a,b=1)=>[BigInt(a),BigInt(b)],plus=([a,b],[c,d])=>[a*d+b*c,b*d];
const L=[F(518,6125),F(-27,49*500),F(-34,125*294),F(-1,24),F(1,35),F(1,175),F(1,245)].reduce(plus);
for(const [[key,n],i] of targetedKeys.map((x,i)=>[x,i])){
 const d=key.split(";")[0].split(",").map((x,j)=>rows[j]-Number(x));
 const u=d.reduce((a,b)=>a+b,0),C=d.slice(3,7).reduce((a,x,j)=>a+BigInt(x)*credit[j],0n);
 if(d.some((z,j)=>z<0||z>0&&(j<3||j>6))||u!==[12,12,11][i]||n!==[300,300,100][i])
  throw Error("shape");
 const [a,b]=[L,F(12-u,6125),F(1,147000),F(C-518n*t,6125n*W),F(i===1?single:save,W)].reduce(plus);
 if(a*1000000n<=34n*b)throw Error("margin");
}
const remaining=[16,17,18,22,23,24];
if(remaining.reduce((a,i)=>a+[...keys][i][1],0)!==992)throw Error("remainder");
~~~
