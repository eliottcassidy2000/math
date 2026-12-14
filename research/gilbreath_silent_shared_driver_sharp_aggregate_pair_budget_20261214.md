# Sharp total of named pair splits in a silent batch

[Weil's diameter budget](https://github.com/eliottcassidy2000/math/blob/22f99262a5b536347575327c015141a690bf249d/research/weil_gilbreath_shared_driver_modular_alias_batch_exact_diameter_20261214.md) counts times when some strict split occurs. Keep all track identities instead: at one time several unordered pairs can strictly straddle the driver, including copies that have merged with other named tracks. The optimum total over the entire chain has a different formula, and it is attained simultaneously for every pair of an arbitrary starting batch, not just for a full progression.

Let \(M\ge2\), \(L=\operatorname{lcm}(M,2)\), and let \(x_1,\ldots,x_k\ge0\) be finitely many named integer seeds in a common residue class modulo \(M\). Iterate a common driver \(x_i\mapsto|x_i-b|\) and require every row to be contained in a single residue class modulo \(M\), which may change. A pair-time is counted if the driver is strictly between the two labeled heights at that time. The exact maximum total, with no prescribed time horizon, is
\[
 \sum_{1\le i<j\le k}\left\lfloor |x_i-x_j|/L\right\rfloor .
\]

For any pair, [Euler's telescope](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) says that distance is unchanged outside a strict straddle and decreases by a positive even number on one. Both distances are multiples of \(M\) by silence, so each such decrease costs at least \(L\). This is an upper bound on each labeled pair even if which track attains an extremum changes.

To attain it, let \(a\) be the current minimum.
- If \(M\) is even, use \(b=a+M/2\) until all tracks agree. A straddle must use a track at \(a\), and the right member is at least \(a+M\). Thus the nearer distance to \(b\) is \(M/2\) and the pair spends exactly \(L=M\). The output is in the common midpoint residue class. Whenever the diameter is positive it strictly decreases; the final diameter is zero.
- If \(M\) is odd, use \(b=a+M\) while the diameter is at least \(2M\). A straddle has one member at \(a\) and its other member at least \(a+2M\), so it spends exactly \(L=2M\). Tracks at the driver are tangencies and cost nothing. The output is silent and the diameter decreases by at least \(M\). At termination every distance is zero or \(M\), exactly its initial residue modulo \(2M\). The two possible final heights may remain distinct.

Every initially available pairwise unit is therefore spent, with the *same* driver sequence. This argument allows arbitrary holes and multiplicities in the batch. On an even-\(M\) progression of \(k\) distinct seeds the sum becomes \(\binom{k+1}{3}\); the number of strict times is only \(k-1\). Do not replace pair-times by times or discard merged labels when counting. The driver sequence is realized by a positive integer right tail via backward integration as in Weil's proof (a positive common translation of the top seeds and driver, if needed, keeps top half-gaps positive). No claim is made that the constructed tail can be required among primes.

## An actual odd-modulus sharp batch

The three four-prime windows
\[
 (96601,96643,96661,96667),\quad
 (70627,70639,70657,70663),\quad
 (7369,7393,7411,7417)
\]
are consecutive, agree in all prime labels modulo six, and have shared right half-gaps \((9,3)\). The two driver values are \(9,6\). The labeled left rows are
\[
 (21,6,12)\longmapsto(12,3,3)\longmapsto(6,3,3).
\]
All rows are silent modulo three. Each step has two strict pair straddles, and the initial pair budget is \(\lfloor15/6\rfloor+\lfloor9/6\rfloor+\lfloor6/6\rfloor=4\). This saturates the aggregate bound without merging all tracks. In contrast the even-modulus fixture in Weil's note does merge all tracks.

~~~js
const P=[[96601,96643,96661,96667],[70627,70639,70657,70663],[7369,7393,7411,7417]];
const prime=x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return false;return x>1};
let rows=[[],[],[]];
for(const w of P){
 let local=[];for(let x=w[0];x<=w.at(-1);x++)if(prime(x))local.push(x);
 if(local.join()!==w.join()||w.some((x,i)=>(x-P[0][i])%6))throw Error('prime fixture');
 let a=w.slice(1).map((x,i)=>(x-w[i])/2);
 if(a.slice(1).join()!=='9,3')throw Error('tail');
 for(let i=0;i<3;i++){rows[i].push(a[0]);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
}
let S=0;
for(let i=0;i<2;i++){
 if(rows[i].some(x=>x%3))throw Error('not silent');
 for(let j=0;j<3;j++)for(let k=j+1;k<3;k++)if((rows[i][j]-[9,6][i])*(rows[i][k]-[9,6][i])<0)S++;
}
if(rows[2].join()!=='6,3,3'||S!==4)throw Error([rows,S]);
~~~

The [per-seed versus pinned flow distinction](https://github.com/eliottcassidy2000/math/blob/77e6f1ac34d9df5030add8cf3fa4bd2ef45c59e5/research/heraclitus_two_sheet_cut_spectrum_pinned_arrow_flow_20261214.md) is the contrasting tournament mechanism: marginal feasibility usually need not glue, but here the extreme driver exhausts all pair budgets jointly. The [multisource Pascal loss account](https://github.com/eliottcassidy2000/math/blob/f9b6c2f210a475778b38b3d7c73fe907d357d775/research/gilbreath_full_cone_pascal_transport_straddle_and_cancellation_20261214.md) explains why this does not transfer unchanged to different or moving drivers, or bound a Gilbreath wall plateau.
