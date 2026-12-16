# An all-prime defect budget for arbitrary eligible Gilbreath words

The [wheel-11 frontier of a particular word](https://github.com/eliottcassidy2000/math/blob/5083ac6a4dd2efc6360b44fbe25ac636ec214d32/research/heraclitus_gilbreath_wheel11_repair_complete_defect_frontier.md) optimizes gap caps and defect counts. Here we let height grow and ask for a worst-case upper and lower bound on the number of defects as the word length varies.

Let w consist of n≥2 letters 1,2, and suppose the half-gap residues h_i=(w_(i+1)−w_i)/2 mod 3 change at every step. Equivalently for a binary word, no constant triple occurs. Fix c=1 or 2. A positive half-gap tape represents w if some starting integer produces its prescribed residues under successive doubled half-gaps; require every neighboring absolute half-gap difference to be c mod 3. A defect is a difference greater than c. All-prime admissible means the offset set omits a residue at every prime.

**Universal upper bound.** Every eligible w has an all-prime admissible representation with exactly ceil((n−1)/4)−1 designated defects, all other differences having magnitude c. This yields an upper bound on the minimum; it does not optimize gap height.

**Linear worst-case lower bound.** At each length n there are eligible words requiring at least floor((n−2)/10) defects, independently of allowed half-gap height. Thus the worst-case number grows linearly for both c=1 and c=2. This is a count of repairs of modular tapes, not occurrences as consecutive primes.

## Preset the seams, then share the endpoint

The required sign of each difference is fixed: choose σ_i∈{−1,+1} with σ_i c≡h_(i+1)−h_i mod 3. Partition the n−1 gaps into runs of four (the last may be shorter); consecutive runs share their common prime vertex, but not their gaps. Within a run, write its gaps as y+a_j, starting with a_0=0 and taking the prescribed signed steps of magnitude c.

Fix an odd prime p≥5. If the current boundary point is any x≠0 mod p, each of the next b≤4 vertices excludes just one starting gap y, since it has form x+2i y+2 sum_(j<i)a_j with 1≤i≤b. Thus at least one y survives, and its next endpoint is again nonzero. This is greedy for each p independently, but all primes use the *same named run boundaries*. At 3 use the prescribed residues; at 2 choose odd start. There is no need to check p>n since fewer than p offsets cannot occupy the whole field.

Use CRT for the initial point and for every run's starting gap separately, on W=product of primes up to n (also include 3 for n=2). The offsets now match each local tape at every tracked prime. Increase or decrease the next run's starting gap by multiples of W until the seam has the proper sign and magnitude in [c+1,c+W]. This cannot affect admissibility or the residue c. Positivity is recovered by adding one common multiple of W to all gaps; this leaves every cumulative offset unchanged modulo those primes. More explicitly the total range is at most (b−1)(W+c)+3bc with b the number of runs, so maximum height can be taken below or equal to W plus that range.

This is a fixed-endpoint version of the [affine phase count](https://github.com/eliottcassidy2000/abstract-structures/blob/aedd6699756f00a087bf87a7cd9bf4bd1f8fc1db/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md). If the first selector is a larger prime p₀ and all smaller wheels are already satisfied by a separate mechanism stable under the allowed lift, a run of p₀−1 gaps can be used at the larger wheels. The unconditional global statement here uses p₀=5.

## A word that forces many different repairs

The [first forbidden wheel-15 unit word](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md), 121212122112, begins and ends in 12. Glue k copies overlapping those two vertices. They share one half-gap, so their ten difference positions per copy are pairwise disjoint. The resulting length-10k+2 word U is eligible and each copy forces a defect in its own difference positions. To see the same for c=2, within any defect-free copy the signed increments are −2 times the c=1 increments; scaling the whole local tape and start by (−2)^(-1) mod 5 gives a defect-free wheel-5 solution for the c=1 signed pattern, impossible. The prescribed word mod 3 is preserved by the integer factor −2 in the forward direction and is enforced separately by CRT in the forced-slope test. Append any eligible letters to reach the requested n. This proves floor((n−2)/10) as a lower bound.

## Replay and nearby ideas

[Cap versus one defect](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) and [cap versus two defects](https://github.com/eliottcassidy2000/math/blob/36ac7a065d6e695e2f89ceb8f75275db75ae4629/research/gilbreath-wheel11-first-word-two-defect-exact-caps.md) show why this uniform construction must not be presented as optimal for a given word. It has larger caps and budgets on those examples. Archive cues: [generic choice loses the Collatz drift](https://github.com/eliottcassidy2000/math/commit/03bcc2cb7625842af65f5f68ef6c1430e5ac6090), [named tournament complement flux](https://github.com/eliottcassidy2000/math/commit/9e3e8fa4feecd0e070eba73e63f3add4aaf9da4d), and [tournament triangle budgets](https://github.com/eliottcassidy2000/math/commit/c3cf550db9ba849e8d1dfb9cf2c6eefc61b550e5). The role of the common endpoint is to permit choosing the next gap phase after checking one actual boundary, not to optimize independent cuts at every prime.

Node replay (all tests use exact offsets and prime wheel masks; CRT shifts are BigInt):
```js
const mod=(x,p)=>(x%p+p)%p;
function repair(w,c){
 const n=w.length, P=[2,3];for(let p=5;p<=n;p+=2)if(P.every(q=>p%q!==0))P.push(p);
 const W=P.reduce((a,p)=>a*BigInt(p),1n);
 const h=[...w.slice(1)].map((v,i)=>mod(2*(+v-(+w[i])),3));
 const s=h.slice(1).map((v,i)=>mod(v-h[i],3)===c?c:-c);
 if(h.slice(1).some((v,i)=>v===h[i]))throw Error("ineligible word");
 const blocks=[];
 for(let j=0;j<h.length;j+=4){
  const a=[0];for(let i=j;i+1<Math.min(j+4,h.length);i++)a.push(a.at(-1)+s[i]);
  blocks.push({j,a,A:0n});
 }
 let X=0n;
 for(const p of P){
  const q=BigInt(p), v=W/q;
  let u=1n;while(v*u%q!==1n)u++;
  const id=v*u;
  let x=p===3?+w[0]:1;X+=BigInt(x)*id;
  for(const b of blocks){
   let t=0;const offs=y=>{let z=x;return b.a.map(a=>z=mod(z+2*(y+a),p));};
   if(p===3)t=h[b.j];else while(t<p&&offs(t).includes(0))t++;
   if(t===p||offs(t).includes(0))throw Error("local");
   b.A+=BigInt(t)*id;x=offs(t).at(-1);
  }
 }
 const zr=a=>(a%W+W)%W, G=[];
 for(const b of blocks){
  const e=zr(b.A), prev=G.at(-1);
  let g=e;
  if(prev!==undefined){
   if(s[b.j-1]>0)g=prev+BigInt(c+1)+zr(e-prev-BigInt(c+1));
   else g=prev-BigInt(c+1)-zr(prev-BigInt(c+1)-e);
  }
  for(const v of b.a)G.push(g+BigInt(v));
 }
 const mn=G.reduce((a,b)=>a<b?a:b), shift=1n+zr(mn-1n)-mn;
 const gaps=G.map(g=>g+shift);
 const off=[zr(X)];for(const g of gaps)off.push(off.at(-1)+2n*g);
 for(const p of P)if(off.some(x=>x%BigInt(p)===0n))throw Error("global");
 if(off.some((x,i)=>x%3n!==BigInt(w[i])))throw Error("letters");
 const dif=gaps.slice(1).map((g,i)=>g>gaps[i]?g-gaps[i]:gaps[i]-g);
 if(dif.some(x=>x%3n!==BigInt(c)))throw Error("difference");
 return {defects:dif.filter(x=>x>BigInt(c)).length,cap:gaps.reduce((a,b)=>a>b?a:b).toString()};
}
for(const w of ["121212122112","121121211221122112121122121",..."2 3 6".split(" ").map(j=>"1212121221".repeat(+j)+"12")])for(const c of [1,2])console.log(w.length,c,repair(w,c));
```
