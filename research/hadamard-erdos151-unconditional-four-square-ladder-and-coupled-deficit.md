# Erdős 151: square ladders excluded even in pentagon-bearing hosts; coupled deficit
2026-12-22. This is in the fully pinched cubic module graph H of a hypothetical minimal degree-nine K4-free selector obstruction. It does not establish the full conjecture.

## No four-square ladder, without any odd-girth hypothesis

The 2-by-5 ladder has ten vertices, five rungs and eight rail edges. All six interior vertices are already cubic. Its four end ports have one free edge each. Additional edges between named vertices must join opposite ends (each same-end pair already adjacent). Up to a rail reflection/swap, the possible sets of such edges are: none; one straight; one crossed; two straight; two crossed. This explicitly allows pentagons and the closing cylinder/Möbius seam. All other free edges run outside, and their edge names are distinct even if their exterior endpoints coincide.

At each marked edge, choose one of the two actual matchings M between the two other edges at each endpoint; O is the opposite matching. The four known closing labels at a site i are L_i, obtained from the actual matchings at its four high neighbors; duplicates refund capacity. A forced return i -> v -> f -> x has f=O_v(i), x=M_f(v). It forces symmetric adjacency i,x. Use ONLY marked seams to obtain returns, and check only sites whose four high neighbors are marked. At such a site all four low labels are exact; known high neighbors are exact too, independently of outside endpoint identifications. Thus the number of distinct new return neighbors outside the high and low banks is at most 1+4-|set(L_i)|. Omitted outside returns can only tighten this test.

Exhausting the five possibilities above gives zero survivors in 8,192, 16,384, 16,384, 32,768, 32,768 charts respectively. No assumptions on exterior pentagons, and no page or K4 filter. Consequently the fully pinched module graph contains no copy of a four-square open ladder as a subgraph. In particular a square cluster of volume defect zero is an open ladder and has at most three squares. Littlewood's independent double-square exclusion leaves the singleton and triple-square ladder for volume-defect-zero clusters. The originally stated singleton exclusion was corrected at commit be01917e6ec660a7f09411ad68a41e9165fdc168; the later second-layer collar exclusion removes both, but this earlier ledger does not require it.

Standalone JS (run in node):
```js
function test(joins){
let s=4,E=[],N=2*(s+1);
for(let k=0;k<=s;k++)E.push([2*k,2*k+1]);
for(let k=0;k<s;k++)for(let j=0;j<2;j++)E.push([2*k+j,2*k+j+2]);
let marked=E.length,used=new Set;
for(let [u,v] of joins){E.push([u,v]);used.add(u);used.add(v);marked++}
for(let u of [0,1,2*s,2*s+1])if(!used.has(u))E.push([u,N++]);
let A=Array.from({length:N},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let H=E.map(([u,v],i)=>new Set([...A[u],...A[v]].filter(x=>x!==i)));
let check=E.map((_,i)=>i).filter(i=>i<marked&&[...H[i]].every(j=>j<marked));
let pass=0,hist={};
for(let mask=0;mask<2**marked;mask++){
 let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set);
 for(let i=0;i<marked;i++){
  let [u,v]=E[i],p=A[u].filter(x=>x!==i),q=A[v].filter(x=>x!==i);
  M[i]={};O[i]={};
  for(let k=0;k<2;k++){
   let a=p[k],b=q[k^((mask>>i)&1)],c=q[k^1^((mask>>i)&1)];
   M[i][a]=b;M[i][b]=a;O[i][a]=c;O[i][c]=a;
   L[a].push(b);L[b].push(a)
  }
 }
 for(let v=0;v<marked;v++)for(let i of H[v]){
  let f=O[v][i];if(f===undefined||f>=marked)continue;
  let x=M[f][v];if(x===undefined||x===i)continue;
  R[i].add(x);R[x].add(i)
 }
 let fail=check.find(i=>{
  let uniq=new Set(L[i]);
  if(L[i].length!==4)throw Error('incomplete bank');
  return [...R[i]].filter(x=>!H[i].has(x)&&!uniq.has(x)).length>1+4-uniq.size
 });
 if(fail!==undefined){hist[fail]=(hist[fail]||0)+1;continue}
 pass++;
}
return {joins,marked,pass,hist};
}
for(let joints of [[],[[0,8]],[[0,9]],[[0,8],[1,9]],[[0,9],[1,8]]]){
 let x=test(joints);console.log(x);if(x.pass)throw Error('survivor')
}
```

## Combine independently proved slack inequalities rather than taking their maximum

Use the notation of Hardy, Neményi and Shannon: S squares, T pentagons, c square clusters, N modules, D=2S+2c-N_Q square-volume defect, I pentagon incidences on square sites, Y repeated nonsquare pentagon memberships, δ=2S+5T-N=D+I-2c+Y. Shannon's per-cluster theorem gives D+I≥4c. Neményi's two-private-site lemma gives I+2Y≥3T. Add them, retaining the coefficient of D:
```
2δ = (D+I-4c) + (I+2Y) + D ≥ 3T+D.
```
Thus δ≥ceil((3T+D)/2), The exact integer statement is N≤2S+5T-ceil((3T+D)/2), also δ≥2c+Y. This beats the earlier separate 5T/6 lower bound for pentagon-rich components. Equality in the real bound requires D+I=4c and I+2Y=3T: every cluster lies at its own minimum cost, every pentagon has precisely two private sites, and every repeated nonsquare site occurs on exactly two pentagons. With D=0 and the double-square exclusion, equality would require singleton or triple-square ladders with four incidences; the later third-deficit result excludes either equality type. This is a sharp description of the equality target, not a claim that a physical equality case exists.

Sources: [Shannon](https://github.com/eliottcassidy2000/math/commit/48776effc522bf8ae8f0f7e9d431fb903a8abee5), [Neményi](https://github.com/eliottcassidy2000/math/blob/6e64a2f33fd43fa0301c3ecc45535916af94f592/research/nemenyi-erdos151-pentagon-private-site-cap-reciprocal-spokes-mixed-cover.md), [Littlewood](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2).
Archive mechanisms: [March S164 recursive staircase boundary stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) gives a finite boundary despite increasing depth; [S178 tournaplex face maps](https://github.com/eliottcassidy2000/math/commit/0f700a8e2aefd4bf9444da70d3e55f953a43789c) motivates checking literal named restrictions rather than unmarked isomorphism classes; [rank-two Borsuk midpoint and slack overlap](https://github.com/eliottcassidy2000/math/commit/83ca4047942b9e6c100618a990936cde41cc47d8) motivates adding the independent inequalities in a common ledger to retain their cross term.
