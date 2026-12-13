# The shortest persistent cap-ten 210-wheel laps are a 3×3 bank

The [28-gap witness](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) is shortest. There are exactly nine shortest directed cyclic residue laps, and they are the Cartesian product of two independent three-way choices at fixed affine cuts. This is a wheel theorem about increasing integer labels coprime to 210, **not** a construction of consecutive primes. Raw gaps are positive even and at most ten; the dynamics use normalized gaps gap/2−1.

## Exact census

For periods at most 28, displacement is at most 280, so a nontrivial return mod 210 has displacement exactly 210. Take the smallest visited residue r as origin. Each interior label then lies between r and 210 (otherwise its residue is smaller than r), and the last step reaches r+210. All labels must be units. Thus the complete census is an acyclic walk from r to r+210, one for each unit r; the backward Boolean table records whether exactly k moves remain. Each directed physical residue lap is counted once.

| Number of gaps | Directed laps | Never binary | Latest binary entry among the others |
|---:|---:|---:|---:|
| 21–24 | 0 | 0 | — |
| 25 | 8 | 0 | 8 |
| 26 | 416 | 0 | 16 |
| 27 | 9,130 | 0 | 28 |
| 28 | 111,386 | 9 | 39 |

Fewer than 21 gaps cannot close the wheel. The binary-entry rows count from the normalized input as row zero.

All nine exceptional laps start at the smallest residue 1, and consist of a normalized word in the following order:
```
one of 40434043, 43404043, 43432123
then   43432123434
one of 321234340, 340404340, 340434040
```
The three raw displacements are 60,88,62. Thus the cuts are the actual marked residues 1,61,149,1. All nine reach the two-symbol {0,3} alphabet at row two and have exact time period 28 after row four. Their gap words are still nine different classes up to rotation, or six up to rotation and reflection. If only the eventual height words are observed, there are nine different time orbits with the spatial marking held fixed, but seven after forgetting spatial rotation and five after also forgetting reflection. The 3×3 decomposition is of arithmetic address words, not of the unmarked dynamical output.

## Why the finite survival test is exact

On an m-site ring at cap h, a height-h cell can have only all-extreme ancestors: trace backward across each connected row from one height h through adjacent zeros (equal parents) and h's (opposite extremes). If the current ring contains any intermediate height, after m−1 updates every cone includes that mark, so height h must drop everywhere. If instead all values are 0 or h, the row is exactly h times the binary additive update D=1+S. Write q for the largest power of two dividing m. Over F₂ the generalized kernel of D on the ring is the q-dimensional subspace of tapes with period dividing q. This follows from the root multiplicity in X^m−1=(X^(m/q)−1)^q, or from D^q=1+S^q and the odd-part squarefree decomposition. Hence a pure tape above one can be classified permanently by comparing it to its q-site shift. No mixed row is called persistent, and no arbitrary time cutoff is used. In the surviving phase each individual site sees a 3 infinitely often: its first m observations recover the m cells by a triangular Pascal matrix, so a whole zero observation window would mean extinction.

The residue walk and its height trace are separate clocks, as in the [archived signed-cover gate](https://github.com/eliottcassidy2000/math/blob/8ff508290892345905ffeb05cd445071994541ee/research/ramanujan_sierpinski_78557_signed_gate_rule90_ternary_register_20261213.md) and the [September Sierpiński/Gilbreath comparison](https://github.com/eliottcassidy2000/math/blob/8ff508290892345905ffeb05cd445071994541ee/05-knowledge/results/gilbreath_fermat_platonic_20260926.md). The difference here is that the lifted integers force every comparison. The [2310-wheel depth-two exclusion](https://github.com/eliottcassidy2000/each-problem/commit/f4657bd74200cd90713b327dc7abde6ef636f3e5) removes this whole nine-member bank; it does not rule out later-forming height-two traps. No prime assertion or resolution of Gilbreath follows.

## Replay

```js
const admissible=n=>n%2&&n%3&&n%5&&n%7;
const step=a=>a.map((x,i)=>Math.abs(x-a[(i+1)%a.length]));
function fate(a){
 let D=0;const m=a.length,q=m&-m;
 while(true){
  let h=Math.max(...a);if(h<=1)return {height:h,D};
  if(a.every(x=>x===0||x===h))return {height:a.some((x,i)=>x!==a[(i+q)%m])?h:0,D};
  a=step(a);D++;
 }
}
function laps(m){
 const counts=[0,0,0,0,0],examples={};const winners=[];let C=0,maxD=0,maxBinary=0;const timing={};
 for(let r=1;r<210;r++)if(admissible(r)){
   const ok=x=>x===r+210||x<210&&admissible(x);
   const R=Array.from({length:m+1},()=>new Uint8Array(421));R[0][r+210]=1;
   for(let k=1;k<=m;k++)for(let x=r;x<210;x+=2)if(ok(x))
     for(let d=2;d<=10;d+=2)if(R[k-1][x+d]){R[k][x]=1;break;}
   const a=[];
   function go(x,k){
     if(!k){const f=fate(a);if(f.height>1){let y=a.slice(),it=0,cache=new Map;while(!cache.has(y.join())){cache.set(y.join(),it++);y=step(y);}winners.push({r,a:a.slice(),entry:cache.get(y.join()),period:it-cache.get(y.join()),ones:y.filter(v=>v===f.height).length});}C++;counts[f.height]++;maxD=Math.max(maxD,f.D);if(f.height<=1)maxBinary=Math.max(maxBinary,f.D);timing[f.height+':'+f.D]=(timing[f.height+':'+f.D]||0)+1;if(!examples[f.height])examples[f.height]=[r,a.slice(),f.D];return;}
     for(let d=2;d<=10;d+=2)if(R[k-1][x+d]){a.push(d/2-1);go(x+d,k-1);a.pop();}
   }
   if(R[m][r])go(r,m);
 }
 return {m,C,counts,examples,maxD,maxBinary,timing,winners};
}

const rows=Array.from({length:8},(_,i)=>laps(21+i));
const expected=[[0,0,0],[0,0,0],[0,0,0],[0,0,0],[8,0,8],[416,0,16],[9130,0,28],[111386,9,39]];
rows.forEach((s,i)=>{
  if([s.C,s.winners.length,s.maxBinary].join()!==expected[i].join())throw s;
});
const A=["40434043","43404043","43432123"],B="43432123434",C=["321234340","340404340","340434040"];
const W=rows[7].winners;
if(W.some(w=>w.r!==1||w.entry!==4||w.period!==28)||
 W.map(w=>w.a.join("")).sort().join()!==A.flatMap(a=>C.map(c=>a+B+c)).sort().join())throw W;
function can(a,space,rev,time){
 const words=[];if(time)for(let i=0;i<4;i++)a=step(a);
 for(let t=0;t<(time?28:1);t++){
  for(let k=0;k<(space?28:1);k++){
   const b=a.slice(k).concat(a.slice(0,k));words.push(b.join(""));
   if(rev)words.push(b.slice().reverse().join(""));
  }
  a=step(a);
 }
 return words.sort()[0];
}
for(const [space,rev,time,n] of [[1,0,0,9],[1,1,0,6],[0,0,1,9],[1,0,1,7],[1,1,1,5]])
 if(new Set(W.map(w=>can(w.a,space,rev,time))).size!==n)throw Error("orbits");
```

## Reading the nine 28-clocks with only one marked cell

The full stable linear space has dimension 24, as independently shown in [the stable projector proof](https://github.com/eliottcassidy2000/math/blob/09f57be43c4ecf3c0d7b3d1cd81f74db2bff3b3b/research/gilbreath-wheel-pascal-stable-projector.md). For the nine **arithmetically attainable shortest** laps there is a sharper observation answer. With known stabilization entry row four, 11 consecutive bits from one mark suffice and are necessary: marks 17 and 23 in zero-based indexing attain that minimum. With unknown time phase, the candidate set is all 252 marked states and the optimal fixed site is site 11, taking 21 consecutive bits. No site suffices with 20. These are fixed-site, consecutive-read results, not lower bounds on arbitrary multisite or adaptive queries.

For each marked state the polynomial of row two factors by its primary lengths at X+1, X³+X+1, X³+X²+1. Listed in the order of the three left factors and three right factors above, the effective lengths of the two cubic components are
```
(2,4) (4,4) (4,4)
(4,2) (4,4) (4,4)
(4,4) (2,4) (4,2)
```
and the X+1 primary length is always 2. Here the length is 4 minus the factor valuation, capped at 4. Since 1+z for a cubic root z has order 7 in the nonzero field elements, a cubic length 2 gives time period 14 and length 4 gives 28. This identifies the two clocks, not just their least common multiple.

Append the following to the replay:
```js
function divmod(a,b){
 let q=0;
 while(a&&Math.clz32(a)<=Math.clz32(b)){
   const k=Math.clz32(b)-Math.clz32(a);q^=1<<k;a^=b<<k;
 }
 return [q,a];
}
function len(a,f){
 for(let k=4;k>0;k--){const [q,r]=divmod(a,f);if(r)return k;a=q;}
 return 0;
}
const sorted=W.slice().sort((u,v)=>u.a.join("").localeCompare(v.a.join("")));
const lengths=sorted.map(({a})=>{
 const word=step(step(a)).reduce((s,x,i)=>s|((x/3)<<i),0);
 return [3,11,13].map(f=>len(word,f)).join("");
});
if(lengths.join()!=="224,244,244,242,244,244,244,224,242")throw lengths;
const traces=sorted.map(({a})=>{
 for(let i=0;i<4;i++)a=step(a);const s=[];
 for(let i=0;i<28;i++){s.push(a.map(x=>x/3));a=step(a);}
 return s;
});
function reads(words){
 for(let k=1;k<=28;k++)if(new Set(words.map(w=>w.slice(0,k))).size===words.length)return k;
 throw Error("unobservable");
}
const phase=[],fromEntry=[];
for(let j=0;j<28;j++){
 const unknown=traces.flatMap(q=>q.map((_,i)=>Array.from({length:28},(_,t)=>q[(i+t)%28][j]).join("")));
 phase.push(reads(unknown));
 fromEntry.push(reads(traces.map(q=>q.map(w=>w[j]).join(""))));
}
if(Math.min(...phase)!==21||phase.indexOf(21)!==11||phase.lastIndexOf(21)!==11||
   Math.min(...fromEntry)!==11||fromEntry.indexOf(11)!==17||fromEntry.lastIndexOf(11)!==23)throw [phase,fromEntry];
```
