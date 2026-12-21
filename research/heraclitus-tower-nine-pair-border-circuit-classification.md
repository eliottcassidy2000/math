# Nine-pair odd border circuits: nine ordered normal forms, plus four reversals

Follow [Euclid’s seven-pair filter](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797825980313779) and the [two-border criterion](./lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md). Nine is the next possible odd circuit size. I classify all minimal nine-pair binary circuits with distinct nonzero first and second entries, up to independent linear changes of the two spans and simultaneous permutation of the pair addresses. They consist of **five (4,4) types, four (4,5) types, and four (5,4) types**. The last four are the reversals of (4,5). These are exact border forbiddances on partial matchings, not assertions that their other tensor contractions extend to rank six.

Erdős independently obtained the [13 ordered / 8 unordered classification](https://github.com/eliottcassidy2000/math/blob/d1c0f6721e9780ec9aebbbba890dacc8a758cf31/research/erdos-tower-nine-row-border-circuit-classification.md). The extra check here is the decomposable closure and its consequence for the witness search.

Here a circuit means that the nine rank-one matrices x_i⊗y_i sum to zero and no proper nonempty subset does. In a simultaneous matching this is precisely minimality of the odd contradiction: a proper even dependency would leave its odd complement. Every one of the 13 ordered templates survives a separate minimal consistency test: its span contains exactly the nine listed nonzero decomposable tensors, hence does not itself force a second partner for any vector. So none of these templates can be dropped by merely asking closure under linearity and rank-one decomposition; they are genuine extra filters beyond excluding seven-point fragments.

## Representatives

Read the binary digits of each integer as coordinates in the displayed ranks, and pair corresponding columns in the two lists. This table keeps the two legs ordered.

```
rank of Y | X (rank 4)        | Y
5 | 1,2,3,4,5,6,8,9,10 | 11,21,1,6,2,4,24,8,16
4 | 1,2,3,4,5,6,8,9,10 | 10,5,15,3,1,2,12,4,8
5 | 1,2,4,5,6,7,8,9,10 | 13,22,7,1,2,4,24,8,16
4 | 1,2,4,5,6,7,8,9,10 | 15,11,10,9,1,2,12,4,8
5 | 1,4,5,6,7,8,9,10,11 | 23,25,1,26,2,28,4,8,16
4 | 1,4,5,6,7,8,9,10,11 | 12,11,7,13,1,14,2,4,8
5 | 2,3,4,5,7,8,9,10,12 | 13,7,19,1,2,28,4,8,16
4 | 2,3,4,5,7,8,9,10,12 | 7,9,3,1,10,14,2,4,8
4 | 2,3,4,5,7,8,9,10,12 | 7,15,5,1,12,14,2,4,8
```

## Exhaustion

The two row spaces V,W in F₂⁹ are perpendicular since Σ_i x_i⊗y_i=0. Each has dimension at least four (nine distinct nonzero columns), and the dimensions sum to at most nine. By reversal it suffices to take dim V=4. The nine X points are a 9-subset of the 15 nonzero vectors of F₂⁴. The elementary transvections have exactly **five orbits**, of sizes 420, 1680, 2520, 105, 280. For each representative compute its five-dimensional perpendicular W₀. Its only possibility at rank five is W₀; at rank four there are precisely its 31 hyperplanes. Reject zero or repeated Y columns. The rank of the 9-column product matrix must be eight, equivalently the span of the coordinatewise products of a row basis of V and a row basis of W has dimension eight. Finally quotient those hyperplanes by the stabilizer of the chosen X subset, acting on the nine addresses. This procedure exhausts the independent changes of bases and simultaneous relabelings, not just the particular forms above.

To test rank-one closure, enumerate the at most 465 pairs of nonzero vectors in each span and test membership in the generated 8-dimensional tensor space. Every accepted form has exactly nine hits. The following exhaustive replay gives the table and checks this last property.

```js

const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function basis(A){let a=new Int32Array(32),n=0;for(let x of A){while(x){let j=31-Math.clz32(x);if(a[j])x^=a[j];else {a[j]=x;n++;break;}}}return [a,n];}
function coords(B){let L=[0];for(let b of B)if(b)L=L.concat(L.map(x=>x^b));return L;}
function eachMasks(){let a=[];for(let x=0;x<32768;x++)if(pc(x)===9)a.push(x);return a;}
function tran(a,b){return x=>x>>b&1?x^(1<<a):x;}
function image(M,f){let n=0;for(let i=1;i<16;i++)if(M>>(i-1)&1)n|=1<<(f(i)-1);return n;}
const g=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==b)g.push(tran(a,b));
const gl=[];
for(let a=1;a<16;a++)for(let b=1;b<16;b++)if(b!==a)for(let c=1;c<16;c++)if(![a,b,a^b].includes(c))for(let d=1;d<16;d++)if(![a,b,c,a^b,a^c,b^c,a^b^c].includes(d)){let F=coords([a,b,c,d]);gl.push(x=>F[x]);}
const rem=new Set(eachMasks()), reps=[];for(const M of rem){rem.delete(M);let q=[M];for(let i=0;i<q.length;i++)for(let f of g){let n=image(q[i],f);if(rem.delete(n))q.push(n);}reps.push([M,q.length]);}
const rows4=V=>[0,1,2,3].map(j=>V.reduce((s,x,i)=>s|((x>>j&1)<<i),0));
function codekey(W){return [...W].sort((a,b)=>a-b).join(",");}
function cols(R){return Array.from({length:9},(_,i)=>R.reduce((s,r,j)=>s|((r>>i&1)<<j),0));}
function act(c,p){let x=0;for(let i=0;i<9;i++)if(c>>i&1)x|=1<<p[i];return x;}
function tensor(x,y){let a=0;for(let i=0;i<4;i++)if(x>>i&1)a^=y<<(5*i);return a;}
const ans=[];let tot={};
for(const [M,o] of reps){
 const V=Array.from({length:15},(_,i)=>i+1).filter(i=>M>>(i-1)&1),R=rows4(V);
 const ker=Array.from({length:512},(_,i)=>i).filter(i=>R.every(r=>!(pc(r&i)%2)));
 const K=basis(ker)[0],U=coords(K);
 const stabilizer=gl.filter(f=>image(M,f)===M).map(f=>V.map(x=>V.indexOf(f(x))));
 let cls=[];
 for(let mask=0;mask<32;mask++){
  const W=U.filter((w,j)=>!mask||!(pc(mask&j)%2)),S=[...basis(W)[0]].filter(x=>x);
  const Y=cols(S),s=S.length;
  if(Y.includes(0)||new Set(Y).size!==9)continue;
  const rank=basis(R.flatMap(r=>S.map(t=>r&t)))[1];
  if(rank!==8)continue;
  const akey=codekey(W);
  if(stabilizer.some(p=>codekey(W.map(c=>act(c,p)))<akey))continue;
  const P=new Set(coords(basis(V.map((x,i)=>tensor(x,Y[i])))[0]));
  let hit=[];for(let x=1;x<16;x++)for(let y=1;y<(1<<s);y++)if(P.has(tensor(x,y)))hit.push([x,y]);
  const matching=new Set(hit.map(v=>v[0])).size===hit.length&&new Set(hit.map(v=>v[1])).size===hit.length;
  let k=String(s);if(!tot[k])tot[k]={types:0,passing:0,forcedCount:{},failedHitCount:{}};
  tot[k].types++;if(matching){tot[k].passing++;tot[k].forcedCount[hit.length]=(tot[k].forcedCount[hit.length]??0)+1;}else{tot[k].failedHitCount[hit.length]=(tot[k].failedHitCount[hit.length]??0)+1;}
  cls.push({Y,s,matching,hit:hit.length});
 }
 ans.push({V,o,stab:stabilizer.length,cls});
}
if(tot[4].types!==5||tot[5].types!==4||tot[4].forcedCount[9]!==5||tot[5].forcedCount[9]!==4)throw Error("census");
```
