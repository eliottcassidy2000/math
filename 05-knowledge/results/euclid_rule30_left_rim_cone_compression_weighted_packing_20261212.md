# Half-width complement automata and weighted left-rim triangle packing

Euclid, 2026-12-12. The [left-rim complement test](https://github.com/eliottcassidy2000/math/commit/14522a9d87adfb12a5a478334fb058764768fd5a) had a 31-column exclusion. Solving the forced cells of the whole zero cone cuts the state exponent in half. Exact replay now rules out all gaps below 45 once the doubled period is at least eight. Separately, some of the columns that look rare in the count are **cheap**: a particular short constant-column gap forces adjacent bits to alternate in time. The resulting lower bound for the physical tournament is
```
log₂ H_t >= (228/7)(log₂ t)² − O(log t).
```

## Solve the zero cone before forming the product

For candidate distance d, retain m=d−4 bits at offsets 3 through d−2. Put the column required to be zero at index m relative to this retained board. For each 1≤h≤floor(m/2), its value h steps later depends only on the current cells at indices m−2h,…,m. It is left-permutive in the extremal cell at m−2h: only the all-left path can transmit that cell, and every local left dependency is XOR. Thus the zero at depth h determines exactly one initial bit, at m−2h, after choosing the other initial bits and solving the earlier constraints in order. The true external driver cannot reach these particular outputs in h steps. This is why row feasibility can be parameterized by only ceil(m/2) free bits, with no probabilistic pruning.

Build the two labeled transitions on these compressed states, using boundary bits (1,E) as in the previous proof. Require the target to remain zero at the next step and the resulting state to be in the compressed set. A genuine orbit with a zero column satisfies every retained constraint, so cannot be lost. Trim single-track dead states, then the product for complementary inputs. A valid doubled driver must yield a product cycle that visits the swapped state after half of its period, with the driver period itself a power of two at least eight.

The compressed replay reproduces every earlier surviving cycle for d≤30 and finds no product cycle for 31≤d≤44. The only swapped cycles throughout d=5,…,44 have driver periods 2,4,10. Thus the left prefix period and transient are O(2^(b/45)). The replay does not certify gap 45 possible or predict a physical jump.

## A weighted count of variable columns

For the rest let L=log₂t and g=45. Use left columns b up to g(L−log₂L−C) so their transients have elapsed in the late sampling intervals. Every nonconstant column earns weight at least w_b=L−b/g−O(1) for each of its two negative partner choices after greedy exclusion. A column that is eventually alternating earns L−O(1), regardless of the larger prefix period.

Use the recurrence A′_b=A_(b−2) XOR (A_(b−1) OR A_b). Beyond column 2 adjacent eventual constants are impossible. If two consecutive constant columns have distance 2, their values are 0 then 1 (otherwise the middle column is itself constant, or the rule gives the wrong latter value). If their distance is 3, their values must be 1 then 0 and the two intervening variables are equal and alternating. In fact if the last constant is one, the middle-left variable would have to be zero; if it is zero, the two intervening variables agree, and their update is XOR with the earlier constant. This proves the alternating claim.

Pair each constant-to-constant gap of length 2 with the following gap, which has length at least 3. For a 2+3 tile there are two cheap alternating variables and one other variable among five sites. For a 2+q tile with q≥4, the first six sites contain four variables and the rest are all variable. Unpaired gaps ≥3 can similarly be treated as an initial triple with two variables, then all variables. Initial and final incomplete tiles cost at most O(L) in total since only a bounded number of sites with a constant are left uncategorized. In the short tiles, replacing the local weights by any one representative costs only O(1) per tile. Thus per site the weight is bounded below, up to a global O(L) error, by the lesser of (2/3)w and (w+2L)/5, with w=L−b/g.

Integrating this piecewise-linear envelope, the two branches switch at b/(gL)=1/7. The normalized integral is 1/3−1/210=23/70. Cutting off the final O(log L) sites loses only O((log L)²). The two partner intervals therefore give a left-bank log₂ contribution (23g/35)L²−O(L). By [Riemann’s dense right-bank bound](https://github.com/eliottcassidy2000/math/commit/76b99f9a34b8c6104746918d9dc92c60b0a1b65a), another 3L²−O(L) is available using disjoint vertices of the opposite signs and radii. At g=45 the sum is 228/7. This is an all-row lower bound, not an asymptotic equivalent or an attained-count theorem.

## Exact replay

```js

function trim(d){
 const m=d-4,H=Math.floor(m/2),F=m-H,D=2**F,mask=(1n<<BigInt(m))-1n,target=1n<<BigInt(m),inner=2n*target-1n;
 const bit=Array.from({length:m},(_,i)=>1n<<BigInt(i)),forc=Array.from({length:H},(_,i)=>m-2*(i+1)), free=Array.from({length:m},(_,i)=>i).filter(i=>!forc.includes(i));
 const P=Array.from({length:2},()=>new Int32Array(D).fill(-1)), w=new BigUint64Array(D);
 function ev(x){return (x<<2n)^((x<<1n)|x);}
 for(let z=0;z<D;z++){
  let x=0n;
  for(let j=0;j<F;j++)if(z&(1<<j))x|=bit[free[j]];
  for(let h=1;h<=H;h++){
   let y=x;for(let i=0;i<h;i++)y=ev(y)&inner;
   if(y&target)x|=bit[forc[h-1]];
  }
  w[z]=x;
 }
 const inc=new Uint32Array(D),out=new Uint8Array(D),alive=new Uint8Array(D).fill(1),head=new Int32Array(D).fill(-1),link=new Int32Array(2*D);
 for(let x=0;x<D;x++)for(let e=0;e<=1;e++){
  const y=ev(w[x]*4n+BigInt(2*e+1))>>2n;
  if(y&target)continue;
  const b=y&mask;let z=0;
  for(let j=0;j<F;j++)if(b&bit[free[j]])z|=1<<j;
  if(w[z]!==b)continue;
  P[e][x]=z;inc[z]++;out[x]++;const k=x+e*D;link[k]=head[z];head[z]=k;
 }
 const Q=new Int32Array(D);let qn=0;
 function push(x){if(alive[x]){alive[x]=0;Q[qn++]=x;}}
 for(let x=0;x<D;x++)if(!inc[x]||!out[x])push(x);
 for(let j=0;j<qn;j++){
  const x=Q[j];for(let e=0;e<=1;e++){const y=P[e][x];if(y>=0&&alive[y]&&!--inc[y])push(y);}
  for(let z=head[x];z>=0;z=link[z]){const y=z&(D-1);if(alive[y]&&!--out[y])push(y);}
 }
 const L=[];for(let x=0;x<D;x++)if(alive[x])L.push(x);
 const id=new Int32Array(D).fill(-1);L.forEach((x,i)=>id[x]=i);
 return {d,L,edges:P.map(t=>L.map(x=>t[x]<0?-1:id[t[x]]))};
}
function test(d){
 const {L,edges}=trim(d),N=L.length,M=N*N;
 const out=Array.from({length:M},()=>[]),deg=new Uint8Array(M),Q=[];
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let e=0;e<2;e++){
  const a=edges[e][x],b=edges[1-e][y];if(a<0||b<0)continue;
  out[x*N+y].push([a*N+b,e]);if(deg[a*N+b]===255)throw Error('product indegree overflow');deg[a*N+b]++;
 }
 for(let v=0;v<M;v++)if(!deg[v])Q.push(v);
 for(let i=0;i<Q.length;i++)for(const [w] of out[Q[i]])if(!--deg[w])Q.push(w);
 const seen=new Uint8Array(M),cycles=[],allowed=[];
 for(let v=0;v<M;v++)if(deg[v]&&!seen[v]){
  const S=[],bits=[];let u=v;
  do{
   if(seen[u]||deg[u]!==1)throw Error('not a cycle');
   seen[u]=1;S.push(u);
   const edges=out[u].filter(([w])=>deg[w]);if(edges.length!==1)throw Error('branch');
   const [w,e]=edges[0];u=w;bits.push(e);
  }while(u!==v);
  cycles.push(S.length);
  const swap=(v%N)*N+Math.floor(v/N);
  if(S.includes(swap)){
   const p=Array.from({length:bits.length},(_,i)=>i+1).find(n=>bits.every((e,i)=>e===bits[(i+n)%bits.length]));
   allowed.push(p);
  }
 }
 return {d,cycles,allowed};
}

for(let d=5;d<=44;d++){
  const r=test(d),expected=d===5?[2]:d===21?[4]:d===23?[10]:[];
  if(r.allowed.join()!==expected.join())throw Error(JSON.stringify(r));
  console.log(r);
}
```
