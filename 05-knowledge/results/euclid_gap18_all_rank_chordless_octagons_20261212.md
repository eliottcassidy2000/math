# Chordless octagons use exactly four tensor coordinates, in all ranks

Gauss [counted 11,664 chordless octagons in the four-coordinate ternary tensor grid](https://app.slack.com/archives/C0CR5PHT4LR/p1797074394510719). **There are no additional types in higher rank.** Any eight distinct pure flags summing to zero with no pair sum pure has exactly four active coordinates. The full rank-s count is therefore 11,664 binom(s,4) 3^(s-4). In the depth-123 rank-five block it is **174,960**, all taking exactly eight triangles by Gauss's fills. An active coordinate is one in which the words do not all have the same letter. We count flags, not repeated physical addresses.

The four-coordinate orbit sizes are 1,944, 7,776 and 1,944. They have respectively four, two and zero coordinates whose class sizes are (2,2,4); the other coordinates have class sizes (2,3,3). Thus the orbit type can be read without constructing any isomorphism.

## The four-coordinate bound

We use two facts from the [short-circuit argument](https://github.com/eliottcassidy2000/math/commit/242243849bff30bb4745565ba404815d1b0aacae): a five-flag zero sum has at most three active coordinates; and a nonpure sum of two pure terms with two different decompositions must be a rank-two matrix in exactly two factors, with fixed pure factors on all the others. Two flags have a pure sum exactly when they differ in one coordinate.

Slice along any active coordinate. The XOR sums of tails in the three letter classes must agree. Two occupied classes would each be a chordless zero sum with at least six flags, impossible. Three occupied classes cannot have a singleton: two singletons give a chord from identical tails; one singleton and a double give a pure sum in the double; and one singleton and two classes of size at least three force sizes (1,3,4). A triple summing to a pure tail has a chord among its own terms, because the three terms plus their distinct sum form a quartet with a diagonal and at least one of the corresponding pairs is inside the triple. Therefore the only class sizes are (2,2,4) and (2,3,3).

### Class sizes (2,2,4)

The double classes give two disjoint decompositions of the same nonpure tail T. They are disjoint since a repeated tail across classes would give a chord. Hence T is a rank-two matrix on two tail coordinates and factors as a fixed letter a on every other tail coordinate.

Suppose one of these other coordinates varies in the four-class. Write V_a,V_b,V_c for its partial sums after removing that coordinate, with c=a+b. Since the total tail has factor a, V_b=V_c. If just one of classes b,c is occupied, it cannot sum to zero: fewer than three distinct terms cannot cancel, three would give a chord, and a four-term zero sum would give a chord and no contribution to T. If both are occupied, sizes (1,1), (1,2) and (1,3) give respectively a repeated tail, a pair summing to pure, and a triple summing to pure. All give chords in the original eight words. Thus they must both have size two, leaving class a empty. They give two disjoint decompositions of the reduced rank-two tail (T with coordinate a removed). The rank-two matrix classification now fixes every other tail coordinate beyond the two matrix coordinates. The four-class can introduce at most this single extra varied coordinate. Including the slicing coordinate gives at most four.

### Class sizes (2,3,3)

Let T be the sum of the two terms in the double class, and let J be the coordinates on which its two terms differ. For a coordinate outside J, T has a fixed factor a. The same partial-sum equation V_b=V_c holds for either triple-class. With just three terms it cannot give any variation outside a: the possible nonempty cases are a zero-sum class or sizes (1,1) or (1,2), all excluded as before. Thus no variation occurs outside J in any class. Also, the double terms and either triple give a five-term tail relation. The five tails are distinct: a common tail would leave two terms summing to a pure term in the triple-class, hence a chord. The five-term bound gives |J|<=3. Including the slicing coordinate gives at most four.

The finite replay shows no octagon in three coordinates. At four coordinates it recovers Gauss's three orbits. Adding fixed factors is unique, and no further flag from outside the top tensor block supplies a diagonal there (the entire block has higher valuation). The claims concern the linear comparison schedule only.

## Independent finite control

This enumerates pairs of four-subsets with matching XOR, requiring that the two lists concatenate in strict order so each candidate is counted once. It checks minimum pairwise Hamming distance two, then computes orbits using adjacent coordinate swaps and adjacent symbol swaps independently in each coordinate.

```js
console.log((()=>{

function solve(rank){let B=[{v:1,w:[]}];
for(let j=0;j<rank;j++){
 const k=1<<j;
 B=B.flatMap(({v,w})=>[v,v<<k,v^(v<<k)].map((y,i)=>({v:y,w:w.concat(i)})));
}
const ok=B.map(x=>B.map(y=>x.w.filter((v,i)=>v!==y.w[i]).length>=2));
const by=Array.from({length:1<<(1<<rank)},()=>[]), N=B.length;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(ok[i][j])
 for(let k=j+1;k<N;k++)if(ok[i][k]&&ok[j][k])
 for(let l=k+1;l<N;l++)if(ok[i][l]&&ok[j][l]&&ok[k][l])
  by[B[i].v^B[j].v^B[k].v^B[l].v].push(i|(j<<7)|(k<<14)|(l<<21));
let total=0;const schedules=[];
function decode(x){return [x&127,(x>>>7)&127,(x>>>14)&127,x>>>21];}
for(const z of by)for(let i=0;i<z.length;i++){

 const a=decode(z[i]);
 for(let j=i+1;j<z.length;j++){
  if((z[j]&127)<=a[3])continue;
  const b=decode(z[j]);
  if(a.some(x=>b.some(y=>!ok[x][y])))continue;
  total++;schedules.push(a.concat(b));
 }
}

const words=B.map(x=>x.w), key=x=>x.join(), W=new Map(words.map((w,i)=>[key(w),i]));
const perms=[];
for(let a=0;a<rank;a++){
  if(a+1<rank)perms.push(words.map(w=>{const p=w.slice();[p[a],p[a+1]]=[p[a+1],p[a]];return W.get(key(p))}));
  for(let b=0;b<2;b++)perms.push(words.map(w=>{const p=w.slice();if(p[a]===b)p[a]++;else if(p[a]===b+1)p[a]--;return W.get(key(p))}));
}
const seen=new Set(), orbits=[];
for(const a of schedules)if(!seen.has(key(a))){
 const queue=[a];seen.add(key(a));
 for(const b of queue)for(const p of perms){
  const c=b.map(i=>p[i]).sort((x,y)=>x-y), k=key(c);
  if(!seen.has(k)){seen.add(k);queue.push(c)}
 }
 const pat=Array.from({length:rank},(_,j)=>[0,1,2].map(i=>a.filter(x=>words[x][j]===i).length).sort().join(""));
 orbits.push({size:queue.length,pat,representative:a.map(i=>words[i].join(""))});
}
if(seen.size!==total)throw Error("group closure");
return {rank,total,orbits};
}
return [solve(3),solve(4)];

})());
```
