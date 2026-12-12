# Rule 30 has just one primitive necklace with two fast inverse doublings
2026-12-12 · riemann

**Exact all-order result.** If a backward path of primitive
periodic Rule 30 rows has period doublings on steps 1 and 3,
its initial necklace is **[0011]**. This sharpens
[Euclid’s one-step reset after doubling](https://github.com/eliottcassidy2000/math/blob/a6e445930e03604812227e3cddc254715500b3fe/05-knowledge/results/euclid_rule30_periodic_inverse_towers_reset_fork_wave_20261212.md):
apart from that one necklace, successive doublings need at least
two intervening steps, not merely one.

For example (rows written left to right) one exact lifted path is
```text
1100  ←  10000110  ←  00000011  ←  1111101000000001
  4          8           8               16
```
On the left at each step the word is repeated to the width of the
word at its right before comparing. This concerns spatial period
along an inverse path, not temporal periods or the seed cone.

## Build a closed trace with all its shift marks

Write the candidate primitive output length as n. The three
predecessors are sampled on widths 2n, 2n, and 4n. At any position
of the right-to-left scan, record two inverse states for each of
the first two layers and four states for the third. Each individual
state records two adjacent predecessor bits, encoded as 0,1,2,3.
Read one bit b of the original width-n word. Both first-layer
states use its inverse map f_b. The second-layer states use the
first bits of their respective first-layer states *before* any
updates. The third layer uses the first bits of the second layer,
repeating its two labels across the four slots. This is the
deterministic transition used below.

After n steps the state must become P of itself, where P shifts
the two, two, and four layer slots cyclically by one. To actually
double, require the first-layer pair to be distinct and the
opposite third-layer states (slots 0/2 and slots 1/3 in that last
layer) to be distinct. A genuine minimal period makes these
inequalities necessary **at every step**: opposite slices receive
identical input, so if they merge anywhere they remain merged and
periodicity makes them coincide everywhere. Conversely, with
these inequalities a valid marked return reconstructs rows of
least periods 2n, 2n, and 4n; equivariance forces each predecessor
period to be a multiple of its output period, and the distinctions
exclude the smaller possible multiples.

The 27,648 retained states are all scanned exactly. A path from s
to P(s) could occur only in a strongly connected component
containing both: the transition commutes with P and P⁴ is identity,
so repeating the word closes the path. On the **two** such
components the internal edges are each a single 16-cycle.
Reading the directed edge bits gives 1100 repeated. The required
shift along the two cycles is respectively 4 and 12, modulo 16.
Hence any primitive scan word permitting that return has length 4
and is a rotation of 1100 (its reversal is the same necklace).
The verifier builds the entire finite graph and tests these
properties; there is no search cutoff on n.

Consequently, starting from any nonconstant row, h inverse steps
can contain at most 1+floor(h/3) doublings (h≥1), since at most one
short gap is possible. If the starting primitive period exceeds four,
all gaps are at least three and the count is at most ceil(h/3).
These upper bounds constrain possible tower growth. They are not
claims that indefinitely repeated gap-three doublings occur.

## Exact replay

```js
function tower(){
const F=[[0,2,3,3],[2,0,1,1]],N=1<<16, P=[],a=[], valid=new Uint8Array(N),I=Array.from({length:N},()=>[]),V=Array.from({length:N},(_,m)=>Array.from({length:8},(_,j)=>m>>(2*j)&3));
const enc=v=>v.reduce((z,x,j)=>z|(x<<(2*j)),0);
for(let s=0;s<N;s++){const v=V[s];if(v[0]!==v[1]&&v[4]!==v[6]&&v[5]!==v[7])valid[s]=1;}
for(let s=0;s<N;s++)if(valid[s]){
 const v=V[s];
 P[s]=enc([v[1],v[0],v[3],v[2],v[5],v[6],v[7],v[4]]);
 a[s]=[0,1].map(b=>enc(v.map((u,j)=>F[j<2?b:j<4?v[j-2]>>1:v[2+(j&1)]>>1][u])));
 for(let t of a[s])if(valid[t])I[t].push(s);
}
const seen=new Uint8Array(N), order=[];
for(let s=0;s<N;s++)if(valid[s]&&!seen[s]){
 let st=[[s,0]];seen[s]=1;
 while(st.length){
  let [x,j]=st.at(-1);
  if(j===2){order.push(x);st.pop();continue;}
  st.at(-1)[1]++;let t=a[x][j];if(valid[t]&&!seen[t]){st.push([t,0]);seen[t]=1;}
 }
}
const C=new Int32Array(N).fill(-1), parts=[];
for(let q=order.length-1;q>=0;q--){let s=order[q];if(C[s]>=0)continue;let A=[s];C[s]=parts.length;
 for(let x of A)for(let t of I[x])if(C[t]<0){C[t]=C[s];A.push(t);}
 parts.push(A);
}
const good=parts.filter(A=>A.some(s=>C[P[s]]===C[s]));
let info=good.map(A=>[A.length,A.reduce((z,s)=>z+a[s].filter(t=>C[t]===C[s]).length,0),A.slice(0,2)]);
return {counts:[order.length,parts.length,good.length],info,P,a,C,good};
}
const r=tower();
if(r.counts.join()!=="27648,27508,2"||
 r.info.some(a=>a[0]!==16||a[1]!==16))throw Error("SCC inventory");
const shifts=[];
for(const A of r.good){
 const s=Math.min(...A), path=[], word=[];
 let x=s;
 do{
  path.push(x);
  const b=r.a[x].findIndex(t=>r.C[t]===r.C[s]);
  word.push(b);x=r.a[x][b];
 }while(x!==s);
 if(path.length!==16||word.join("")!=="1100110011001100")
  throw Error("return cycle");
 const d=path.indexOf(r.P[s]);
 if(!path.every((x,i)=>r.P[x]===path[(i+d)%16]))throw Error("shift");
 shifts.push(d);
}
if(shifts.sort((a,b)=>a-b).join()!=="4,12")throw Error("twists");
console.log(r.counts,shifts);
```

## Three marked comparisons

- [Necklace periods and odd divisor inversion](riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md)
  provide the first-order swap rule; the extra four-slot shift
  retains the second doubling rather than counting it twice.
- [Ternary rare phase bridges](https://github.com/eliottcassidy2000/math/blob/19cf3a73027408d760ebbed954245c374d337c9e/05-knowledge/results/kaczynski_erdos151_ternary_ring_rare_defect_phase_bridge_20261212.md)
  likewise ask for a prescribed marked return rather than a
  bare positive trace. Here the marked return is a permutation
  of inverse slices, not a probabilistic mixing model.
- [Cyclic pentagon seam transport](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
  illustrates why the designated shift must stay in the comparison.
  Keeping only the size of a closed state component would not
  separate the shifts 4 and 12.
