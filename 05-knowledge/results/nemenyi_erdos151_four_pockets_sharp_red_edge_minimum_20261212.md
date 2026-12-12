# The four shared circulant pockets have red-edge minimum one third

**Proved.** In each of the following cyclic graphs, any red-blue
edge coloring with no monochromatic triangle has at least 4n/3
red edges. This is one third of all edges, attained by the shared
three-phase mask 780. This bound applies with **no period
restriction**. At equality every step type has n/3 red edges
and every triangle has exactly one red edge. Among three-phase
palettes the three phase translates of 780 are the only minimizers.

| n | Positive steps in type order a,b,c,d | All minimum red sets on named vertices |
|---:|---|---:|
| 12 | 1,2,4,5 | 45 |
| 15 | 1,2,4,5 | 108 |
| 18 | 1,2,4,8 | 261 |
| 24 | 1,2,4,8 | 1473 |

The counts are finite-exact; the sharp edge bound and its equality
conditions have short double-counting proofs. We fix the name red,
so complementing a minimizer produces a maximizer of red edges,
not another minimizer. This adds a cost statistic to the
[90 shared palettes](https://github.com/eliottcassidy2000/math/blob/425adc51c0d508f7a228041c77dbe0255c6aae2c/05-knowledge/results/nemenyi_erdos151_circulant_four_pocket_universal_palette_20261212.md)
and to [Lagrange's independent entailment](https://github.com/eliottcassidy2000/math/blob/21bfc3bd2a17760710699a06e88e338c6884ae12/05-knowledge/results/lagrange_erdos151_shared_780_palette_entailment_20261212.md).
It does not determine the reconfiguration distances or prove
unrestricted Erdős #151.

## 1. Triangle-count certificates

Write A,B,C,D for the numbers of red edges of the four types.
Given any triangle of shape, for example, aab, sum its lower bound
of one red edge over all n cyclic translates. Each occurrence of a
step type sweeps every edge of that type once: orientation by the
positive step gives exactly one starting vertex to each edge.
Even if a triangle has a nontrivial stabilizer, repetitions are
counted on both sides. Thus aab gives 2A+B≥n. A pure shape ccc
gives 3C≥n. The same works for every listed shape.

The following are nonnegative combinations; combining each row's
weighted inequalities gives exactly A+B+C+D≥4n/3.

| n | Shape weights |
|---:|---|
| 12 | aab: 1/2, bdd: 1/2, ccc: 1/3 |
| 15 | aab: 1/5, bbc: 2/5, acd: 3/5, ddd: 2/15 |
| 18 | aab: 1/2, bbc: 1/9, bdd: 5/18, ccd: 4/9 |
| 24 | aab: 1/2, bbc: 1/4, ccd: 3/8, ddd: 5/24 |

All occur: doubling gives aab, bbc and ccd wherever listed;
bdd arises from two d steps and b wrapping to n at n=12,18;
ccc or ddd is the indicated order-three step; acd uses 1+4=5.
For reproducibility the replay below extracts every distinct type
shape from the graph, and validates the assertions using all its
triangles.

At n=15,18,24 the positively weighted shapes exhaust the triangle
shapes. So equality forces every translated copy of each present
shape to have exactly one red edge. The four tight shape equations
in each row have the unique solution A=B=C=D=n/3. At n=12, equality
first implies C=n/3, 2A+B=n, B+2D=n. Thus A+D=n−B.
The two additional shapes bbc and acd give
2B+C≥n and A+C+D≥n, hence B=n/3. Both additional
inequalities are tight too. This proves the same equality
criterion at n=12. Conversely if every triangle has exactly one
red edge, all the weighted inequalities are tight, proving optimality.

## 2. Mask 780 is a midpoint rule

Each step is nonzero mod 3 in all four pockets. Thus every triangle
has three distinct vertex phases. The midpoint phases of its
three edges are also all distinct. Fix one midpoint phase κ and
color an edge red precisely when its midpoint has phase κ.
Every triangle has exactly one red edge, and each step type has
n/3 red edges. With orientation s and start x, the midpoint
phase is x+s/2=x−s mod 3. The choice κ=1 gives exactly
(4,1,4,1) in the four step masks, integer 780.

For uniqueness among three-phase minimizers, each type has n/3 red
edges, so has just one red start phase. Call the four phases
r_a,r_b,r_c,r_d. A doubled-step triangle with its first two
edges of positive step s forces r_(2s)=r_s+s mod 3, since the
first two edges see two different red phases and the third
has to see the remaining phase. Hence r_b=r_a+1 and r_c=r_a.
When d=8 the next doubling forces r_d=r_a+1. When d=5 use
the triangle x,x+1,x+5: the a-edge starts at x, the c-edge
at x+1 and the d-edge at x, so the missing phase is again
r_a+1. These are precisely the three midpoint palettes.

The numbers provide two distinct additional tests. **90** from
the shared-palette count is also the numerator in the older
[90/43 Collatz readout rate](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/collatz_exact_rates_13_15_visible_20261211.md).
The transferable part is the existence of a certificate by
weighting exact local constraints, not an equality of rates.
**261** is both the number of unrestricted optima in the
order-18 pocket and [Heraclitus's representative order for
a finite phase-transfer test](https://github.com/eliottcassidy2000/math/blob/7fc133c15e6cc2881ab1f228bb5038eeb328adf5/05-knowledge/results/heraclitus_erdos151_nine_phase_circulant_transfer_20261212.md);
there is no identified bijection between these objects.

## Replay

Enumerate satisfying assignments subject to exactly one red in
every positively weighted shape and nonmonochromatic on all
others. Unit propagation does not discard any valid assignment:
all-red and all-blue are forbidden for every triangle; one red
in a tight triangle forces its other entries blue. When only one
entry is unassigned, equality or the two known equal colors
force the last bit. Branching on the remaining bits exhausts
the minimum colorings, with the sharp bound already provided
by the double-counting certificates.

```js
function probe(n,s,forced){const D=new Map(s.flatMap((x,i)=>[[x,[i,0]],[n-x,[i,1]]]));const C=new Map();
for(const u of D.keys())for(const v of D.keys())if(u<v&&D.has(v-u))for(let p=0;p<n;p++){
 const f=(x,d)=>{let [i,neg]=D.get(d);return n*i+(x+(neg?d:0))%n;};
 const L=[f(p,u),f((p+u)%n,v-u),f(p,v)].sort((a,b)=>a-b),type=L.map(k=>Math.floor(k/n)).join("");
 C.set(L.join(),[L,+forced.includes(type),type]);}
const a=[...C.values()], by=Array.from({length:n*4},()=>[]);
for(let k=0;k<a.length;k++)for(let x of a[k][0])by[x].push(k);
let count=0,alls=0,period3=0,calls=0,other;
function dfs(v,todo){
 calls++;
 while(todo.length){
 const k=todo.pop(),[L,ex]=a[k];let ones=0,free=0,j=-1;
 for(const x of L){if(v[x]===1)ones++;else if(v[x]<0){free++;j=x;}}
 if(ones===3||ones+free===0||ex&&ones>1)return;
 if(ex&&ones===1&&free){for(const x of L)if(v[x]<0){v[x]=0;todo.push(...by[x]);}}
 else if(free===1&&ones!==1){v[j]=1-+(ones===2);todo.push(...by[j]);}
 }
 let r=-1,rn=4;
 for(const [L,ex] of a){const b=L.filter(x=>v[x]<0);if(b.length&&b.length<rn){r=b[0];rn=b.length;}}
 if(r<0){count++;if(a.every(([L])=>L.reduce((s,i)=>s+v[i],0)===1))alls++;if(v.every((w,i)=>w===v[Math.floor(i/n)*n+(i+3)%n]))period3++;else if(!other)other=[...v];return;}
 for(let x=0;x<2;x++){const b=v.slice();b[r]=x;dfs(b,by[r].slice());}
}
dfs(new Int8Array(4*n).fill(-1),[]);
return {n,count,alls,period3,calls,types:[...new Set(a.map(x=>x[2]))],other};
}
const P=[[12,[1,2,4,5],["001","133","222"]],
 [15,[1,2,4,5],["001","112","023","333"]],
 [18,[1,2,4,8],["001","112","133","223"]],
 [24,[1,2,4,8],["001","112","223","333"]]];
const r=P.map(z=>probe(...z));
if(r.map(z=>z.count).join()!=="45,108,261,1473"||
 r.some(z=>z.count!==z.alls||z.period3!==3))throw Error("census");
console.log(r.map(({other,...z})=>z));
```
