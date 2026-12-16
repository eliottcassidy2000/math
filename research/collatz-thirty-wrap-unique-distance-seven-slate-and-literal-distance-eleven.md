# Rigid parity at distance seven, and 52 literal cells at distance eleven

Use the same fixed ten orders and 30-wrap **absolute parity-incidence** alphabet as the [33-cell three-error bank](./collatz-thirty-wrap-absolute-three-fault-sharp-thirty-three.md). This note does not decode raw larger-versus-smaller checkpoint orders.

**Every optimal 33-cell bank attains the sparse-site quota of 18**, not just the displayed witness. More generally, at d≡7 mod 8, any bank reaching n=(37d+5)/8 has the same signature 1015 and the same rigid weighted cut pattern. Separately, **52 distinct literal products** at distance eleven correct five wrong reports and meet the lower bound. The coordinates below fit radius 23064; no optimality in radius is asserted.

## A unique parity minimizer

Let h(v) be the answer distance for an input difference v, and let s be the XOR of all read masks, counted with their multiplicities. Then h(v) mod 2 is exactly the binary dot product of v with s. Keep the weighted dual D of the [24-cell optimum](./heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md): total weight 37, charge of each available mask at most 8. For odd d and any valid length-n bank, decompose the budget slack as

    8n−37d = sum_(reads a)(8−charge(a)) + sum_(v in D) weight(v)(h(v)−d).

Every summand is nonnegative. The second sum is at least C(s), the total weight of records whose dot product with s is zero, because their h(v) is even and must be at least d+1. A 1,024-word replay gives min C=5, agreeing with the [five-dependency parity surcharge](./collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md). It also gives the extra fact that **only s=1015**, the all-ones word with site 3 cleared, attains five.

Consequently whenever the overall slack is exactly five, all used masks have charge 8, the distances at v∈{8,960,36,895} are exactly d+1, and every other weighted distance is exactly d. The dual includes all ten singleton differences. Thus every vertex has distance exactly d except site 3, which has d+1. In particular sites 2,5,7 each have d incident reads, and the 2⊕5 difference (mask 36) has distance d+1. Among this alphabet the only mask meeting two of the three sparse sites is 36 itself. Its multiplicity is forced to be (d−1)/2 by adding the two singleton incidences and subtracting their XOR distance. The union then contains (5d+1)/2 reads, attaining the [sparse-triple lower bound](./collatz-absolute-sparse-triple-joint-repeat-quota.md). At d=7 this is 18 reads and exactly three copies of mask 36. This is forced for every optimal bank, even if repeated masks are permitted.

For d=11 the parity lower bound is n≥ceil((37·11+5)/8)=52. The physical certificate below supplies 52 distinct products, with minimum distance eleven and 14 nonzero differences at that minimum. It keeps the original fixed mixed-phase board and, for the distinct-products assertion, does not invoke arbitrary repetition of the abstract increment.

```js
const A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512], D=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const cells=[[1,4173,3661],[1,4239,3604],[3,18035,17789],[3,18176,17651],[3,18486,17355],[5,20497,19379],[5,20515,19362],[5,20629,19255],[5,20779,19116],[9,20396,20224],[9,20477,20144],[9,20530,20092],[2,7138,4086],[10,16481,15927],[530,19615,17843],[386,21721,21484],[386,22297,20929],[386,22389,20843],[386,22445,20791],[386,23064,20233],[36,14938,14504],[36,15112,14337],[36,15131,14319],[36,15457,14017],[36,15509,13970],[260,16997,16996],[260,16998,16995],[8,5956,3148],[520,12592,11912],[72,17480,17162],[584,17791,16862],[584,18565,16159],[584,18618,16113],[584,19615,15294],[144,11336,11227],[144,11839,10750],[80,13892,13742],[208,19602,19478],[208,19748,19334],[208,19891,19195],[48,20434,20242],[48,20510,20167],[48,20641,20039],[48,20781,19904],[96,18949,18710],[96,19012,18648],[128,9137,4643],[768,14182,14102],[768,14268,14017],[768,14544,13751],[768,14821,13494],[512,7091,7051]];
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const mask=P=>M.reduce((s,m,i)=>s|((((P%m)^(P%(m+12)))&1)<<i),0);
const hit=a=>D.reduce((s,[v,w])=>s+w*par(v&a),0);
const all=new Set();for(const m of M)for(let j=1;j<=30;j++)
 for(let p=j*m;p<j*(m+12)&&p<31*M[0];p++)all.add(mask(p));
if (all.size!==30||A.some(a=>!all.has(a)||hit(a)>8)||
 D.reduce((s,[v,w])=>s+w,0)!==37)throw Error("fractional dual");
const sig=Array.from({length:1024},(_,s)=>s).filter(s=>37-hit(s)<=5);
if(sig.join()!=="1015"||37-hit(1015)!==5||
 D.filter(([v])=>!par(v&1015)).map(([v])=>v).join()!=="8,960,36,895")
 throw Error("parity slack");
const S=new Set();for(const [a,x,y] of cells){
 const p=x*y;if(mask(p)!==a||p>=31*M[0]||S.has(p)||
 Math.max(x,y)>23064||Math.max(x,y)>=M[0])throw Error("physical");
 S.add(p);
}
const d=Array.from({length:1023},(_,i)=>cells.reduce((s,[a])=>s+par(a&(i+1)),0));
if(S.size!==52||Math.min(...d)!==11||d.filter(x=>x===11).length!==14)
 throw Error("distance");
```
