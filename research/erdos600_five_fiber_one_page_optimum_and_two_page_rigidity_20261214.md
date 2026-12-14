# Sharp five-fiber comparison: 36 versus 51 edges

For three independent shores of size five and a positive page requirement, the one-page optimum is **36 edges**, with **five** optimal types up to relabeling within shores and permuting shores. The [previous 51-edge two-page optimum](https://github.com/eliottcassidy2000/math/blob/164ec71c9c40aeb316a630f842f447c8814b9048/research/erdos600_uneven_81_vertex_lift_and_exact_five_fiber_mask_20261214.md) is **unique** up to the same equivalence, and therefore its 15 single-page and 36 two-page edges are forced at the optimum. The exact ratio between the two template optima is 17/12. This continues the [sharp four-fiber comparison](https://github.com/eliottcassidy2000/each-problem/blob/a0b8dfce643eef77304283d970ec995e36d2695f/erdos-600/four-fiber-one-page-sharp-comparison.md), not the asymptotic answer to [Erdős #600](https://www.erdosproblems.com/600). No comparison between arbitrary graph extrema at order 135 is being made here.

Any cap-one base graph with n vertices and m edges can use either mask on each unique old page. On 5n vertices this gives 12m one-page edges or 17m one/two-page edges. Thus the 27-line host gives 1,620 and 2,295 respectively at order 135. These are sharp in that local fiber design.

## One-page: exact induced-matching partition

Fix the AB block. Every C vertex whose spokes are nonempty chooses an induced perfect matching on its two chosen neighbor sets; conversely its two sets are precisely the endpoints of that matching. The required AB edges must be partitioned by at most five such induced matchings, with empty types restored as padding. Each block has the same size M because each triangle uses one edge in every block and every edge has exactly one page. The rectangle search starts at M≥11, exhausts all AB masks modulo row and column relabeling, and branches at the least uncovered AB edge, so permutations of the five C types do not multiply the output. The 28 successful normalized encodings at M=12 fall into five types once all three shores are allowed to permute. All 13-or-more-edge AB boards failed the partition test.

The five witnesses below write AB as five row masks, then each C vertex as a pair of A/B masks. Bits are ordered 0,…,4. Distinct representatives may have the same degree sequence; that does not identify the type.

1. `[[3,3,12,21,26],[[17,9],[9,6],[22,21],[14,26],[24,3]]]`
2. `[[3,3,12,21,26],[[17,9],[13,26],[22,21],[10,6],[24,3]]]`
3. `[[3,5,9,17,30],[[17,5],[15,30],[18,3],[20,17],[24,9]]]`
4. `[[3,5,9,17,30],[[17,5],[15,30],[18,9],[20,17],[24,3]]]`
5. `[[3,5,10,22,25],[[9,5],[19,14],[14,25],[20,18],[24,3]]]`

## Two pages: exact equality search

Take AB to be a densest block. At ≥51 edges it misses at most eight of its 25 entries. A C vertex still contributes a rectangle, but the retained AB trace can now have both degree-one and degree-two sites. The once/twice record is necessary even if two different C vertices have the same type. Canonicalize AB, sort the C types, and retain only covers of all AB edges, with no third coverage and no other block denser than AB. The equality scan has a **single normalized encoding** at ≥51:
```
[7,7,25,30,30], [[7,30],[7,30],[27,25],[27,25],[28,7]]
```
It has 17 edges in each pair block. Independent computation directly from the trace gives 29 triangles and hence 2·51−3·29=15 one-page edges. The two-page census also explains why the [separable edge versus single-page tradeoff](https://github.com/eliottcassidy2000/math/blob/5676c8b0a333a1167e9b648198a23e60671162a4/research/erdos600_two_crown_separable_edge_single_page_frontier_20261214.md) cannot be inferred just from edge totals, except where rigidity has been proved.

## Executable certificates

```js
const one=(()=>{

const V=[0,1,2,3,4], perms=[];const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function perm(A){if(A.length===5){perms.push(A);return;}for(const x of V)if(!A.includes(x))perm([...A,x]);}perm([]);
const maps=perms.map(p=>Array.from({length:32},(_,x)=>p.reduce((s,i,j)=>s|((x>>i&1)<<j),0)));
let max=11, reps=[], boards=0, steps=0, totals={};
const key=a=>a.reduce((s,x)=>32*s+x,0);
function board(R,e){
 if(e<max)return;
 const code=key(R);
 for(const h of maps)if(key(R.map(x=>h[x]).sort((a,b)=>a-b))<code)return;
 const F=R.reduce((s,x,i)=>s|(x<<(5*i)),0);boards++;
 const L=Array.from({length:25},()=>[]);let largest=0;
 for(let a=1;a<32;a++)for(let b=1;b<32;b++){
  const k=pop(a);if(k!==pop(b))continue;let seen=0,m=0;
  for(let i=0;i<5;i++)if(a>>i&1){const q=R[i]&b;if(pop(q)!==1||(seen&q)){m=0;break;}seen|=q;m|=q<<(5*i);}
  if(!m)continue;largest=Math.max(largest,k);
  for(let i=0;i<25;i++)if(m>>i&1)L[i].push([m,a,b]);
 }
 if(5*largest<e)return;
 function cover(S,k,P){
  steps++;
  if(!S){totals[e]=(totals[e]??0)+1;if(e>max){max=e;reps=[];}if(e===max)reps.push([R,P]);return;}
  if(pop(S)>k*largest||k===0)return;
  let i=31-Math.clz32(S&-S);
  for(const [m,a,b] of L[i])if((S&m)===m)cover(S^m,k-1,[...P,[a,b]]);
 }cover(F,5,[]);
}
function gen(A,lo,e){if(A.length===5){board(A,e);return;}for(let x=lo;x<32;x++)if(e+pop(x)+(4-A.length)*5>=max)gen([...A,x],x,e+pop(x));}
gen([],0,0);
return {max,total:max*3,boards,steps,totals,reps};

})();
if(one.max!==12||one.reps.length!==28)throw Error("cap one");
const groups=((reps)=>{

const V=[0,1,2,3,4],Ps=[];function go(A){if(A.length===5){Ps.push(A);return;}for(const i of V)if(!A.includes(i))go([...A,i]);}go([]);
const ms=Ps.map(p=>Array.from({length:32},(_,z)=>p.reduce((a,i,j)=>a|((z>>i&1)<<j),0)));
const R3=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function can(R,Q){
 const X=Array.from({length:15},()=>new Uint8Array(15));
 const set=(i,j)=>X[i][j]=X[j][i]=1;
 for(const i of V)for(const j of V)if(R[i]>>j&1)set(i,5+j);
 for(const i of V)for(const j of V){if(Q[i][0]>>j&1)set(10+i,j);if(Q[i][1]>>j&1)set(10+i,5+j);}
 let best=Infinity;
 for(const [a,b,c] of R3){
  const edge=(u,x,v,y)=>X[5*u+x][5*v+y];
  const R=V.map(i=>V.reduce((z,j)=>z|(edge(a,i,b,j)<<j),0));
  const U=V.map(k=>V.reduce((z,i)=>z|(edge(a,i,c,k)<<i),0));
  const W=V.map(k=>V.reduce((z,j)=>z|(edge(b,j,c,k)<<j),0));
  for(let p=0;p<120;p++)for(let q=0;q<120;q++){
   const rb=Ps[p].reduce((z,i)=>32*z+ms[q][R[i]],0);
   const t=V.map(i=>ms[p][U[i]]*32+ms[q][W[i]]).sort((u,v)=>u-v);
   const key=t.reduce((z,i)=>1024n*z+BigInt(i),BigInt(rb));
   if(best===Infinity||key<best)best=key;
  }
 }
 return String(best);
}
let groups={};for(const [R,Q] of reps){const k=can(R,Q);(groups[k]??=[]).push([R,Q]);}
return groups;
})(one.reps);
if(Object.values(groups).map(x=>x.length).sort((a,b)=>a-b).join()!=="3,5,6,6,8")throw Error("canonical types");
const two=(()=>{

function verify(t,target){
const K=(1<<t)-1,P=1<<t, pc=new Int8Array(1<<Math.min(20,t*t));
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const pop=m=>pc[m&(pc.length-1)]+pc[m>>Math.min(20,t*t)];
const V=Array.from({length:t},(_,i)=>i), perms=[];
function perm(A,mask){if(A.length===t){perms.push(A);return;}for(const i of V)if(!(mask>>i&1))perm([...A,i],mask|1<<i)}perm([],0);
const maps=perms.map(pi=>Array.from({length:P},(_,r)=>pi.reduce((a,i,j)=>a+((r>>i&1)<<j),0)));
const stats=Array(t*t+1).fill(0),calls=Array(t*t+1).fill(0), maxMiss=Math.floor((3*t*t-target)/3);
let witness=null,reps=[], split={};
function board(rows,m){
 const key=a=>a.reduce((v,x)=>v*P+x,0),v=key(rows);
 for(const h of maps)if(key(rows.map(x=>h[x]).sort((a,b)=>a-b))<v)return;
 const board=rows.reduce((v,x,i)=>v|(x<<(t*i)),0), need=target-(t*t-m);stats[m]++;
 let L=[];
 for(let A=0;A<P;A++)for(let B=0;B<P;B++){
  if((!A||!B)&&(A||B))continue;
  const w=pc[A]+pc[B];if(w+(t-1)*2*t<need)continue;
  let bits=0, ok=true, bdeg=Array(t).fill(0);
  for(let i=0;i<t&&ok;i++)if(A>>i&1){const J=B&rows[i],c=pc[J];if(!c||c>2){ok=false;break;}bits|=J<<(i*t);for(let j=0;j<t;j++)bdeg[j]+=J>>j&1;}
  if(!ok||V.some(j=>B>>j&1&&(!bdeg[j]||bdeg[j]>2)))continue;
  L.push([w,bits,A,B]);
 }
 L.sort((a,b)=>b[0]-a[0]);
 if(!L.length||t*L[0][0]<need)return;
 const suffix=new Int32Array(L.length+1);
 for(let i=L.length-1;i>=0;i--)suffix[i]=suffix[i+1]|L[i][1];
 function rec(j,k,w,once,twice,l,r,seq){
  calls[m]++;
  if(!k){if(w>=need&&once===board&&l<=t*t-m&&r<=t*t-m){let T=0;for(const [A,B] of seq)for(let i=0;i<t;i++)if(A>>i&1)T+=pc[B&rows[i]];let S=2*(t*t-m+w)-3*T;split[S]=(split[S]??0)+1;reps.push({rows,seq,w,S});}return;}
  if((board&~(once|suffix[j]))!==0)return;
  
  for(let i=j;i<L.length;i++){
   const [q,mask,A,B]=L[i];
   if(w+k*q<need)break;
   if(twice&mask)continue;
   const a=l+pc[A],b=r+pc[B];
   if(a>t*t-m||b>t*t-m)continue;
   rec(i,k-1,w+q,once|mask,twice|(once&mask),a,b,[...seq,[A,B]]);
  }
 }
 rec(0,t,0,0,0,0,0,[]);
}
function traverse(m,arr,lo){
 
 if(arr.length===t){board(arr,m);return;}
 for(let x=lo;x<P;x++){const z=m+t-pc[x];if(z<=maxMiss)traverse(z,[...arr,x],x);}
}
traverse(0,[],0);
return {t,target,stats:stats.filter((v,i)=>i<=maxMiss),calls:calls.filter((v,i)=>i<=maxMiss),split,reps};
}
return verify(5,51);
})();
if(two.reps.length!==1||two.reps[0].w!==34||two.reps[0].S!==15||
  two.reps[0].rows.join()!=="7,7,25,30,30")throw Error("cap two");
```
