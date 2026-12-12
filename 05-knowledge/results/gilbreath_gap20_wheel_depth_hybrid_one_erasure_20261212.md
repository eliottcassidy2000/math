# Two ways to read maximal gap-20 depth, and the unique joint erasure bank

On the 80 wheel addresses selecting the 31 full 200-site gap-20 completions, depth takes values 13,15,16 with address counts 66,10,4. There is a unique minimal noiseless decoder in each pure measurement model (CRT residues only or site membership only):

* The unique two-prime decoder is {71,83}. In offset-residue coordinates, 71 equal to 69 gives depth 15; 83 equal to 65 gives depth 16; all other addresses give depth 13. The two exceptions never occur together. As a single test, 83 alone detects 16. Read 71 first and only query 83 if 71 is 19: this needs a second query on 12 of 80 addresses.
* The unique two-site decoder is {353,480}, in half-offsets. Omission of 353 means depth 15; omission of 480 means depth 16. Neither omitted means depth 13, and both omitted never occur.

The combined bank {71,83,353,480} is the **unique minimum fixed one-erasure decoder** among all CRT residue reads together with all 208 site-membership reads. CRT-only erasure correction is impossible: there are addresses of differing depth differing only at 71 or only at 83. Nevertheless the two-prime decoder can be patched on demand. If 71 is erased, read site 353. If 83 is erased, read site 480. Each is the unique single-site patch, even if all other CRT residues are available.

These statements concern exact finite addresses for the full-size family only, not prime creation or the finite depth of smaller completions.

## Exact test and proof of optimality

Use Hardy's [marked census](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) and Euler's [wheel readouts](https://app.slack.com/archives/C0CR5PHT4LR/p1797072466634389). For each size-200 completion W, the allowed offset residues at q are exactly those missing from W mod q. Form their product for odd q up through 89. This gives the 80 addresses; the nonconstant coordinates are precisely 61,67,71,73,79,83. The coverage/occurrence qualifications are the same as in the wheel model: the assumed primality of the retained sites is not proved here.

For two addresses of different depth, mark the wheel coordinates and physical sites at which their readings differ. A noiseless fixed bank must hit each such difference set. With one known erasure it must hit every one at least twice. Delete duplicate constraints and those containing another. The resulting hybrid list has ten inclusion-minimal difference sets. Branch on an unsatisfied constraint, trying every unused read in it. This is exhaustive, since every extension must meet that constraint in at least one further place. There is no solution using at most three hybrid reads and the only four-read solution is the stated bank. The same test with only the physical positions gives the unique noiseless pair. To check a one-site adaptive patch, intersect the site differences of all unequal-depth address pairs that agree on the remaining prime reads; the intersection is {353} or {480}, respectively. There are 40 and 8 conflicting address pairs after deleting the respective prime from the full bank, so CRT-only correction cannot evade either ambiguity.

For the uniform address distribution, the exact optimal mean of the prime-only decoder is 23/20 reads. The counts of addresses in nonmonochromatic first-read fibers, in order 61,67,71,73,79,83, are 70,64,12,78,80,72. On every such address any deterministic decoder must make at least a second read. The 71-first policy reaches the lower bound, and randomizing the choice of first prime cannot improve it.

Euler's single-coordinate move graph also separates the sources of depth change: exactly twenty 71-labeled edges go from 13 to 15, and four 83-labeled edges from 13 to 16. The four 61 bridge edges all join depth-13 boards, so the geometrically costliest move does not change this depth observable.

## Replay

The first block enumerates the template family from the six Hardy bases, reads binary depths, and generates the finite wheel addresses. The remaining checks use just those addresses.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
function yes(c,msg){if(!c)throw Error(msg);}
function holes(S,p){const seen=new Set(S.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));}
function row(S){const a=S.slice(1).map((v,i)=>v-S[i]);let l=a.length;for(let d=0;d<122;d++,l--)for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);return a.slice(0,l);}
const occ=S=>Q.filter(p=>p>2&&p<=S.length).every(p=>holes(S,p).length);
function pack(xs){return xs.reduce((m,x)=>m|(1n<<BigInt(x)),0n);}
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
let U,all;
for(let k=0;k<B.length;k++){
 const S=B[k];yes(S.length===124&&row(S)[0]===7&&occ(S),"boundary");
 const cuts=Q.filter(p=>p>2&&p<=125).map(p=>[p,holes(S,p)]).filter(([,H])=>H.length===1).map(([p,H])=>[p,H[0]]);
 yes(same(cuts,force),"forced classes");
 const E=Array.from({length:738},(_,x)=>x).filter(x=>cuts.every(([p,r])=>x%p!==r));
 if(k===0){U=E;all=pack(U);}else yes(same(U,E),"single-site envelope");
 const C=U.filter(x=>!S.includes(x));yes(U.length===208&&C.length===84,"universe sizes");
 const P=Q.filter(p=>p>2&&p<=208).map(p=>[p,holes(S,p).map(r=>C.filter(x=>x%p===r))]);
 yes(P.every(([,A])=>A.length),"base admissibility");
 const active=P.filter(([,A])=>A.every(r=>r.length));
 yes(same(active.map(([p])=>p),[47,59,61,71,83,89]),"active primes");
 const pairTest=active.filter(([,A])=>A.length===2);yes(pairTest.length===1&&pairTest[0][0]===47,"pair-only prime");
 const guard=active.map(([,A])=>A.map(pack)),seen=new Set();
 function go(i,m){if(i===guard.length){seen.add(m);return;}for(const x of guard[i])go(i+1,m|x);}
 go(0,0n);
 const o=[...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]),M=[];
 for(const [n,m] of o) {
  if(!M.some(p=>(p&m)===p)){M.push(m);pools[0].add(m);}
  for(let target=8;target<=9;target++){
   if(n===target)pools[1+target-8].add(m);
   if(n===target-1)for(const x of C){const bit=1n<<BigInt(x);if(!(m&bit))pools[1+target-8].add(m|bit);}
  }
 }
 sizes.push([o.length,M.length]);
}
const rec=[...pools[0]].map(m=>{const a=U.filter(x=>!(m>>BigInt(x)&1n)).map((x,i,A)=>i?x-A[i-1]:0).slice(1);let l=a.length,d=0;while(a.slice(0,l).some(v=>v>1)){for(let j=0;j<l-1;j++)a[j]=Math.abs(a[j]-a[j+1]);l--;d++;}return [m,d,pop(m)];});
const tops=rec.filter(r=>r[2]===8).map(([m,d],i)=>[i,m,d,U.filter(x=>!(m>>BigInt(x)&1n))]);
const qs=Q.filter(q=>q>2&&q<=89);
const storeRows=[];for(const [i,m,d,S] of tops){const choices=qs.map(q=>holes(S,q));const f=(j,v)=>{if(j===choices.length){storeRows.push([i,d,v]);return;}for(const x of choices[j])f(j+1,[...v,x]);};f(0,[]);}
const coords=qs.map((q,j)=>[q,j]).filter(([q,j])=>new Set(storeRows.map(r=>r[2][j])).size>1);
const rows=storeRows.map(([i,d,v])=>({i,d,v:coords.map(([q,j])=>v[j])}));
console.log((()=>{
const tags=[["depth",r=>r.d],["deep15",r=>r.d>=15],["last16",r=>r.d>=16]];
const out={};
for(const [name,f] of tags){
 let reads=[],min=100;
 for(let v=1;v<(1<<coords.length);v++){const bits=Array.from({length:coords.length},(_,i)=>i).filter(j=>v>>j&1);if(bits.length>min)continue;
  const map=new Map;let good=true;for(const r of rows){const k=bits.map(i=>r.v[i]).join();const d=f(r);if(map.has(k)&&map.get(k)!==d){good=false;break;}map.set(k,d);}
  if(good){if(bits.length<min)reads=[];reads.push(bits.map(i=>coords[i][0]));min=bits.length;}
 }
 const solve=(R,v)=>{if(R.every(r=>f(r)===f(R[0])))return {cost:0,target:f(R[0])};let opt={cost:100};for(let j=0;j<coords.length;j++)if(!(v>>j&1)){
   const m=new Map;for(const r of R){const a=m.get(r.v[j])??[];a.push(r);m.set(r.v[j],a);}if(m.size===1)continue;
   const children=[...m].map(([x,Y])=>[x,solve(Y,v|1<<j)]);const depth=1+Math.max(...children.map(c=>c[1].cost));if(depth<opt.cost)opt={cost:depth,prime:coords[j][0],children};
 }return opt;};
 out[name]={reads,adaptive:solve(rows,0)};
}
return {coords,number:rows.length,dist:Object.fromEntries([13,15,16].map(d=>[d,rows.filter(r=>r.d===d).length])),out,last:rows.filter(r=>r.d===16)};

})());
console.log((()=>{

const hist={}, conditional={};const hand={};
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
 const a=rows[i],b=rows[j];if(a.i===b.i)continue;
 const k=coords.flatMap(([p],k)=>a.v[k]===b.v[k]?[]:[p]);if(k.length!==1)continue;
 const d=[a.d,b.d].sort(),key=[...k,...d].join();
 (hist[key]??=new Set()).add([a.i,b.i].sort().join());hand[key]=(hand[key]||0)+1;
}
for(const p of [71,83]){const j=coords.findIndex(([q])=>q===p);const map={};for(const r of rows){const z=map[r.v[j]]??={};z[r.d]=(z[r.d]||0)+1;}conditional[p]=map;}
return {edges:Object.fromEntries(Object.entries(hist).map(([k,v])=>[k,v.size])),hand,conditional};
})());
console.log((()=>{

return coords.map(([q],j)=>{const M=new Map;for(const r of rows){const a=M.get(r.v[j])??[];a.push(r.d);M.set(r.v[j],a);}return [q,[...M.values()].filter(a=>new Set(a).size>1).reduce((n,a)=>n+a.length,0)];});

})());
console.log((()=>{

const out={};for(const p of [71,83]){
 const j=coords.findIndex(([q])=>q===p), witnesses=[];let mask=all;
 for(let i=0;i<rows.length;i++)for(let k=i+1;k<rows.length;k++){const a=rows[i],b=rows[k];if(a.d===b.d||a.v.some((v,l)=>l!==j&&v!==b.v[l]))continue;
  mask&=tops[a.i][1]^tops[b.i][1];witnesses.push([a.i,b.i,a.d,b.d,a.v,b.v]);
 }
 out[p]={n:witnesses.length,sites:U.filter(x=>mask>>BigInt(x)&1n),first:witnesses[0]};
}return out;
})());
console.log((()=>{

const out={};for(const p of [71,83]){
 const j=coords.findIndex(([q])=>q===p), witnesses=[];let mask=all;
 for(let i=0;i<rows.length;i++)for(let k=i+1;k<rows.length;k++){const a=rows[i],b=rows[k];if(a.d===b.d||a.v.some((v,l)=>l!==j&&[71,83].includes(coords[l][0])&&v!==b.v[l]))continue;
  mask&=tops[a.i][1]^tops[b.i][1];witnesses.push([a.i,b.i,a.d,b.d,a.v,b.v]);
 }
 out[p]={n:witnesses.length,sites:U.filter(x=>mask>>BigInt(x)&1n),first:witnesses[0]};
}return out;
})());
console.log((()=>{

const pairs=[];
for(let i=0;i<rows.length;i++)for(let k=i+1;k<rows.length;k++){const a=rows[i],b=rows[k];if(a.d===b.d)continue;const m=tops[a.i][1]^tops[b.i][1];const wp=a.v.reduce((v,x,j)=>x===b.v[j]?v:v|(1n<<BigInt(738+j)),0n);pairs.push([m,m|wp]);}
const calc=(col,level,K)=>{
 const C=[...new Set(pairs.map(p=>p[col]))].sort((a,b)=>pop(a)-pop(b));
 const f=[];for(const b of C)if(!f.some(a=>(a&b)===a))f.push(b);
 const allSol=new Set(), reject=new Set();
 function go(k,m){if(reject.has(m))return;reject.add(m);
  const bad=f.find(c=>pop(m&c)<level);if(bad===undefined){allSol.add(m);return;}if(k===0)return;
  for(let r=bad&~m;r;r&=r-1n)go(k-1,m|(r&-r));
 }go(K,0n);
 const pr=m=>[...U,...coords.map((_,j)=>738+j)].filter(x=>m>>BigInt(x)&1n).map(x=>x<738?x:"p"+coords[x-738][0]);
 return {count:allSol.size,first:[...allSol].slice(0,18).map(pr),minCore:f.length,example:pr(f[0])};
};
return {site2:calc(0,1,2),site3er:calc(0,2,3),mix3er:calc(1,2,3),mix4er:calc(1,2,4)};

})());
```
