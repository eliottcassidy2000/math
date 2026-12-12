# Four adaptive bits and phase-blind error correction for the gap-20 bank

[Hadamard](https://github.com/eliottcassidy2000/math/commit/3fe0590ba1d517b39bfbf5a2434c8edca30990f0) showed that the marked residue set at 107 identifies the twelve oriented gap-20 boundary words. The full set is not needed: **four adaptive membership bits are enough and necessary**; the unique smallest fixed bank is **six** bits. The full profile still distinguishes the words if its origin is forgotten. With bit errors and independently unknown origins, the first two-prime bank correcting one error is **139,193**.

## The six forced bits

Use the loop order in the linked bank generator, interleaving each word with its reversal, numbered 0–11. The allowed-set differences for pairs (6,0), (7,1), (5,1), (2,0), (3,1), (4,0) at 107 are respectively the singletons at 9, 15, 38, 49, 82, 93. All six locations are therefore compulsory in a fixed reader. Reading those six separates all words, proving uniqueness of the optimum. The singleton pairs also show why even the *full* profile at this prime cannot withstand one adversarial erasure.

Adaptively, ask at 99 to learn orientation. For a forward word, use 9 for the binary menu, then 49 and, if needed, 93 for the ternary menu. For a reversed word use 15, then 38 and, if needed, 82. The first ternary bit is 1 exactly at the middle menu value within the chosen orientation, so the second is unnecessary then. Four worst-case bits are optimal because three distinguish at most eight words. Under a uniform word, this procedure averages 11/3 bits: four leaves at depth 3 and eight at depth 4, optimal even among unrestricted binary trees for twelve equally likely items.

## Unknown phase, or noisy profiles

Without the residue origin, canonically compare the cyclic gap strings of allowed sites up to rotation. The first prime with twelve cyclic orbits is still 107. If reflections are forgotten too, six dihedral orbits first appear at the same prime. These are **full** profile reads, not four membership queries with an unknown address system.

Under independent unknown origins in several prime profiles, the distance between two words is the sum of the per-prime minimum cyclic Hamming distances. This follows by independent shifts. The one-profile distance is exactly `|S|+|T|−2 max_h |S∩(T+h)|`; counting all cross differences computes the maximum. For reflection-blind profiles, minimize each summand over reflections too and decode the six reversal classes. Error budgets count flipped membership bits across all chosen profiles, and disjoint Hamming balls of radius e require distance at least 2e+1.

The smallest-maximum-prime banks, with lexicographic ties resolved, coincide for the twelve-word rotation-only test and the six-class dihedral test:

| Required distance | Two primes | Three primes |
|---|---|---|
| 3 | 139, 193 | 107, 127, 137 |
| 4 | 223, 241 | 107, 139, 193 |
| 5 | Impossible | 139, 193, 223 |

Distance 3 corrects one error; distance 5 corrects two. One prime cannot correct even one error, and two primes cannot correct two: fix two words differing in only their binary-menu site. At every prime, at zero shift their distance is at most two, since just one forbidden residue is removed and one inserted. This is a global obstruction; the other minima in the table need only a finite prime scan up to 241. None of these statements improves a prime-start sieve bound or asserts an occurrence of a boundary word.

## Archive connections

- [Binary readers at positive error radii](https://github.com/eliottcassidy2000/math/commit/8a60e2ed415abb256fd14b432783429527e7ce27): the relevant radius applies after minimizing over the unknown phase, not after choosing one canonical representative.
- [Marked binary-form Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/cc009293777132f2a0a96f6e389e4cff5c17ec21): anchors retain a mark in that model. Here the circular-gap comparison removes the mark entirely and the census measures the exact price of doing so.
- [Totient support switches](https://github.com/eliottcassidy2000/math/commit/9edb83df462e91968b3c55387dc23419b4e43015): a one-support replacement suggests testing near-neighbors first. Here it gives the uniform distance upper bound even at arbitrarily large primes.

## Standalone JavaScript replay

```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}
const A=bank.map(w=>{const s=[0];for(const c of w)s.push(s.at(-1)+2*(c===":"?10:Number(c)));return s;});
const ps=[];for(let p=2;p<=241;p++)if(ps.every(q=>p%q))ps.push(p);
function prof(p){return A.map(s=>{const b=Array(p).fill(1);for(const x of s)b[(p-x%p)%p]=0;return b;});}
function cyc(v,rev=false){
 const z=v.flatMap((a,j)=>a?[j]:[]), p=v.length;
 let g=z.map((q,i)=>(z[(i+1)%z.length]+p-q)%p);
 if(rev)g.reverse();
 return g.map((_,i)=>g.slice(i).concat(g.slice(0,i)).join()).sort()[0]||"";
}



const V=prof(107), all=(1<<12)-1;const reads=[...new Map(V[0].map((_,r)=>[V.reduce((m,v,i)=>m|(v[r]<<i),0),r]))].filter(([z])=>z&&z!==all);
const memo=new Map;function dep(S){
 if((S&(S-1))===0)return [0,-1];
 if(memo.has(S))return memo.get(S);let best=[1000,-1];
 for(const [z,r] of reads){const a=z&S,b=S^a;if(!a||!b)continue; const d=1+Math.max(dep(a)[0],dep(b)[0]);if(d<best[0])best=[d,r];}
 memo.set(S,best);return best;
}

const rr=[9,15,38,49,82,93];
function key(i,R){return R.map(r=>V[i][r]).join();}
if(new Set(V.map((_,i)=>key(i,rr))).size!==12||dep(all)[0]!==4)throw Error("reader");
for(const [i,j,r] of [[6,0,9],[7,1,15],[5,1,38],[2,0,49],[3,1,82],[4,0,93]])
 if(V[i].flatMap((x,k)=>x!==V[j][k]?[k]:[]).join()!==String(r))throw Error("forced bit");
if(ps.filter(p=>new Set(prof(p).map(v=>cyc(v))).size===12)[0]!==107)throw Error("cyclic onset");
if(ps.filter(p=>new Set(prof(p).map(v=>[cyc(v),cyc(v,true)].sort()[0])).size===6)[0]!==107)throw Error("dihedral onset");
function cd(v,w){
 const p=v.length, inv=v.reduce((a,b)=>a+b,0)>p/2?0:1;
 const a=v.flatMap((x,i)=>x===inv?[i]:[]), b=w.flatMap((x,i)=>x===inv?[i]:[]);
 const count=new Uint16Array(p);let n=0;
 for(const i of a)for(const j of b){const d=j-i;const z=++count[d<0?d+p:d];if(z>n)n=z;}
 return a.length+b.length-2*n;
}
const pairs=[];for(let i=0;i<12;i++)for(let j=0;j<i;j++)pairs.push([i,j]);
const W=[], Z=[], shape=[];
for(let i=0;i<6;i++)for(let j=0;j<i;j++)shape.push([2*i,2*j]);
for(const p of ps){const V=prof(p); W.push(pairs.map(([i,j])=>cd(V[i],V[j])));Z.push(shape.map(([i,j])=>Math.min(cd(V[i],V[j]),cd(V[i],V[j+1]))));}
const out=[];
for(const [mat,name] of [[W,"cyclic"],[Z,"dihedral"]]){
 for(const d of [3,4,5])for(let k=2;k<=3;k++){
  let end=null;
  function ok(v){for(let i=0;i<mat[0].length;i++){let s=0;for(const u of v)s+=mat[u][i];if(s<d)return false;}return true;}
  search:for(let j=k-1;j<mat.length;j++)for(let i=0;i<j;i++)if(k===2){if(ok([i,j])){end=[ps[i],ps[j]];break search;}}else for(let h=i+1;h<j;h++)if(ok([i,h,j])){end=[ps[i],ps[h],ps[j]];break search;}
  out.push([name,d,k,end]);
 }
}
const good=[["cyclic",3,2,[139,193]],["cyclic",3,3,[107,127,137]],["cyclic",4,2,[223,241]],["cyclic",4,3,[107,139,193]],["cyclic",5,2,null],["cyclic",5,3,[139,193,223]]];
if(JSON.stringify(out)!==JSON.stringify([...good,...good.map(row=>["dihedral",...row.slice(1)])]))throw Error("bank minimum");
console.log(rr,out);

```
