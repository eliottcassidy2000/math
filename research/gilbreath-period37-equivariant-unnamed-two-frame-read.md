# Period 37: Frobenius-invariant readout without an invariant sheet frame

Build on [Heraclitus’s two calibrated frames](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md), [Euler’s fixed XOR for pentagons](https://github.com/eliottcassidy2000/math/blob/b12942a10e0551aef7c8f003a9cf80e4f54bf99b/research/gilbreath-period37-pentagon-fixed-xor-mask.md), and the [rooted tournament cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md). All statements concern this auxiliary clock, not actual prime gaps or global arithmetic descent.

At each color of an unordered quadrilateral report, write s,t for the two calibrated sign bits, without naming their order. Read D=s XOR t and, if needed, B=s AND t (the agreed-one bit). Both are invariant under swapping the two frames, so Frobenius only permutes colors. The per-color record (D,B) is a ternary read: both zero, disagreement, or both one.

**Exact reduction.** Of the 486 two-candidate bags, D resolves 360. On the remaining 126 pairs, B differs in exactly one position for 108 pairs and two positions for 18; hence the ternary report always recovers the entire signed quadrilateral. The count by ternary Hamming distance over all 486 pairs is 108 at distance 1, 288 at distance 2, 90 at distance 3. Thus the ternary report by itself is not an arbitrary single-error code.

**Fixed versus moving read.** A single additional fixed XOR of B can resolve the 126 pairs. Its minimum support is 27 colors with exactly two minima. The singleton constraints force one whole 18-cycle of colors. The doubleton constraints form a second, disjoint 18-cycle of colors, with every edge joining a color to its fifth Frobenius translate, up to reversal. Since gcd(5,18)=1, this is one even cycle; the XOR must take exactly one endpoint per edge. Its two alternating selections each add 9 colors. In particular **no fixed Frobenius-invariant mask works**, since its membership is constant on each color orbit. This is a stronger and different obstruction than the absence of a fixed sheet gauge.

Nevertheless, **one equivariantly chosen physical B reading** suffices after reading D. The 126 unresolved pairs form seven free Frobenius orbits (six singleton types and one doubleton type). Their base color bags have trivial stabilizer: no bag is fixed by the ninth iterate, and a bag of four distinct colors from free 18-orbits can only have a nontrivial stabilizer of order two. On each orbit representative choose one color at which both candidates agree within each frame pair but their agreed values are opposite. Transport that selection with Frobenius. This is well-defined, and the measured bit does not depend on which frame was named first. Therefore the obstruction to a constant invariant XOR does not obstruct equivariant reconstruction from the two-frame carrier. One extra bit is sharp because D alone has collisions.

**Transfer.** The [Vandermonde carry register](https://github.com/eliottcassidy2000/math/blob/e89af5ec9fe113a652735599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md) suggests retaining the small character register rather than the whole defect. The [Rule 30 seam pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggests one joint query at the ambiguous overlap. The [discrete determinant gate](https://github.com/eliottcassidy2000/abstract-structures/blob/2faeb7a9722f51c6f49546bc56b1de53648ab105/abstract-concepts/discrete-determinant-gate-for-rational-tangent-phases.md) suggests changing coordinates before insisting on an invariant scalar. Here the stable carrier is the pair of frames, and the residual query moves with the report. The analogue for arithmetic descent would need a genuine global carrier and a proof of compatibility, not just enumerated finite gauges.

## Exact replay (JavaScript / BigInt)

Use the cyclotomic field directly: 2 has order 36 mod 37, so the all-ones polynomial of degree 36 is irreducible over F2. Color labels are the field values themselves, not logs in any chosen order. The clocks agree under relabeling. Both frames are normalized at quotient vertex 18.

```javascript

const P=(1n<<37n)-1n;
function mul(a,b){let c=0n;while(b){if(b&1n)c^=a;b>>=1n;a<<=1n;if(a>>36n)a^=P}return c}
function pw(a,k){let b=1n;for(;k;k>>=1){if(k&1)b=mul(a,b);a=mul(a,a)}return b}
const t=Array.from({length:37},(_,i)=>pw(2n,i)^pw(2n,(37-i)%37)), E=[],color=new Map();
for(let i=1;i<19;i++){E[i]=[];for(let j=i+1;j<19;j++){const inv=pw(mul(t[i],t[j]),262142); E[i][j]=[j-i,i+j].map(k=>{const c=pw(mul(t[k],inv),511).toString();if(!color.has(c))color.set(c,color.size);return color.get(c)})}}
const D=new Map();
for(let a=1;a<=15;a++)for(let b=a+1;b<=16;b++)for(let c=b+1;c<=17;c++)for(let d=c+1;d<=18;d++)
for(const v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])for(let s=0;s<16;s++){
const w=v.map((i,k)=>{const j=v[(k+1)%4], f=(s>>k)&1;return [E[Math.min(i,j)][Math.max(i,j)][f],(1<<(i-1))^(1<<(j-1)),f] }).sort((a,b)=>a[0]-b[0]);const key=w.map(x=>x[0]).join(",");
if(!D.has(key))D.set(key,[]);D.get(key).push(w)
}
const rows=[...D.values()].filter(x=>x.length>1); 
function bit(n){n^=n>>16;n^=n>>8;n^=n>>4;return (0x6996>>(n&15))&1}
function signs(w,g){return w.reduce((s,[c,e,f],i)=>s+((bit(g&e)^f)<<i),0)}
const a=70844,b=105457;
const cs=rows.map(([x,y])=>[signs(x,a),signs(x,b),signs(y,a),signs(y,b),x,y]);
const amb=cs.filter(([p,q,r,s])=>p===s&&q===r);
const hist={};for(const [p,q,r,s] of cs){const wt=x=>x.toString(2).replaceAll('0','').length;const d=Math.min(wt(p^r)+wt(q^s),wt(p^s)+wt(q^r));hist[d]=(hist[d]??0)+1}


const wt=x=>x.toString(2).replaceAll("0","").length, pairs=[];
for(const [p,q,r,s,x] of cs)if((p^q)===(r^s))pairs.push(x.filter((_,i)=>(((p&q)^(r&s))>>i)&1).map(x=>x[0]));
const f=[...color.keys()].map(c=>color.get(mul(BigInt(c),BigInt(c)).toString())), orb=[],idx=[];for(let i=0;i<f.length;i++)if(idx[i]===undefined){const a=[];let j=i;do{idx[j]=orb.length;a.push(j);j=f[j]}while(j!==i);orb.push(a)}
function solve(eq,weight){const graph=weight.map(()=>[]),ones=new Set(eq.filter(x=>x.length===1).map(x=>x[0]));for(const [u,v] of eq.filter(x=>x.length===2)){graph[u].push(v);graph[v].push(u)}
const seen=new Set(), result=[];let options=1;
for(let i=0;i<weight.length;i++)if(!seen.has(i)){const st=[[i,0]], bins=[[],[]], s=new Set([i]), mark=new Map([[i,0]]);seen.add(i);while(st.length){const [u,j]=st.pop();bins[j].push(u);for(const v of graph[u]){if(!s.has(v)){s.add(v);seen.add(v);st.push([v,1-j]);mark.set(v,1-j)}else if(mark.get(v)===j)return null}}
let h=bins.map(a=>a.some(x=>ones.has(x))),w=bins.map(a=>a.reduce((s,i)=>s+weight[i],0));if(h[0]&&h[1])return null;const pick=h[0]?0:h[1]?1:w[0]<=w[1]?0:1;if(!h.some(Boolean)&&w[0]===w[1])options*=2;result.push(...bins[pick])}
return {n:result.reduce((s,i)=>s+weight[i],0), options,result};}
const raw=solve(pairs,f.map(()=>1)), inv=solve(pairs.map(x=>x.map(i=>idx[i])),orb.map(x=>x.length));

const assert=(a)=>{if(!a)throw Error("verification failed")};
assert(D.size===146880-486 && rows.length===486 && rows.every(x=>x.length===2));
const wt2=x=>x.toString(2).replaceAll("0","").length, dist={};
for(const [p,q,r,s] of cs){const k=wt2(((p^q)^(r^s))|((p&q)^(r&s)));dist[k]=(dist[k]??0)+1}
assert(dist[1]===108 && dist[2]===288 && dist[3]===90);
assert(pairs.length===126 && orb.length===8 && orb.every(x=>x.length===18));
const unit=pairs.filter(x=>x.length===1).map(x=>x[0]), dbl=pairs.filter(x=>x.length===2);
assert(unit.length===108 && new Set(unit).size===18 && unit.every(i=>idx[i]===idx[unit[0]]));
assert(dbl.length===18 && new Set(dbl.map(x=>x.join(","))).size===18);
for(const [a,b] of dbl){const A=orb[idx[a]],delta=(A.indexOf(b)-A.indexOf(a)+18)%18;assert(idx[a]===idx[b] && idx[a]===idx[dbl[0][0]] && idx[a]!==idx[unit[0]] && [5,13].includes(delta))}
const f9=i=>{for(let j=0;j<9;j++)i=f[i];return i};
assert(cs.every(([p,q,r,s,x])=>(p^q)!==(r^s)||x.some(([c])=>!x.some(([e])=>e===f9(c)))));
assert(raw.n===27 && raw.options===2 && inv===null);
```
