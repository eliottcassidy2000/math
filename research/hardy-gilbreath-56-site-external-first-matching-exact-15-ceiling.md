# Exact 15 ceiling for external-first, then matching-block policies on the 56-site prism

[Kaczynski's cube-port spine theorem](https://github.com/eliottcassidy2000/math/blob/fcb9a40bc87a200e618805d58755c96783e434cf/research/gilbreath-even-cube-port-spine-exact-erasure-law.md) gives 15 guaranteed pairs at 28 erasures on the 56-site prism of eight cube-minus-corner fragments. The full unrestricted upper bound remains 16. Here the following **strictly restricted policy class cannot close the gap**:

- Initially query only external skeleton links, adaptively and in any order.
- At any point stop querying external links, except for a matching of remaining links; keep that matching and all internal surviving edges. Finish adaptively in disjoint single fragments and matched dumbbells.

This includes the even-spine policy, by keeping the inter-dumbbell links for the first phase and discarding other links. We prove exact guarantee 15 for this entire class, despite the ability to adaptively choose the final matching.

## All-accept adversary

Accept *every* external probe during the first phase, spending zero erasures. Each such link uses its own distinct original cube port, so all queried external links are available. If A denotes the queried subset of the 12 skeleton links, we have |A| successful pairs and every cube has lost exactly deg_A(v) of its three ports.

No further external links are available outside the chosen matching M contained in E\A. On each single fragment the exact success profile depends only on the number of deleted ports. On each dumbbell the bridge port is intact and the exact profile depends only on the two counts of deleted other ports. Each symmetry used here is a permutation of the three coordinate axes of Q3 fixing its removed corner. The local profile recurrence is the one in the [matched dumbbell proof](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/research/gilbreath-matched-cube-port-dumbbells-erasure-profile.md); its fixed-budget upper bounds allow an adversary to assign budgets to blocks before playing the residual phase, regardless of interleaving. All marginal deletion costs are nondecreasing, so the globally cheapest available marginal losses attain the minimum sum without violating the local order.

The following code calculates those marked profiles independently, then enumerates all 4,096 possible A and all 108 skeleton matchings. Even choosing the best remaining matching, the maximum total success over all A with size k is
```
[14,14,14,15,15,15,14,14,14,13,12,12,12]
```
in order k=0,...,12. None can force 16. The distribution of the best possible totals over all A is 87 states with 12, 1,098 with 13, 2,654 with 14, 257 with 15.

## Exact replay

```js
function profile(n,a,b){
 const E=[];
 for(let g=0;g<n;g++)for(let u=1;u<8;u++)for(let v=u+1;v<8;v++)
  if([1,2,4].includes(u^v))E.push((1<<(7*g+u-1))|(1<<(7*g+v-1)));
 if(n===2)E.push(1|(1<<7));
 let V=0,ports=n===1?[1,2,8]:[2,8];for(let i=0;i<a;i++)V|=ports[i];
 if(n===2)for(let i=0;i<b;i++)V|=ports[i]<<7;
 const X=E.map(w=>E.reduce((s,v,j)=>s|(v&w?1<<j:0),0)), memo=new Map;
 const mask=E.reduce((s,w,i)=>s|((w&V)?0:1<<i),0);
 function f(A,e){
  if(!A)return 0;
  let k=A*32+e;if(memo.has(k))return memo.get(k);
  let ans=0;
  for(let D=A;D;D&=D-1){let h=D&-D,j=31-Math.clz32(h),z=1+f(A&~X[j],e);
   if(z<=ans)continue;
   if(e)z=Math.min(z,f(A^h,e-1));ans=Math.max(ans,z);
  }memo.set(k,ans);return ans;
 }
 let p=Array.from({length:E.length+1},(_,e)=>f(mask,e));
 let c=Array(7).fill(0),last=0,prev=0;
 for(let i=1;i<p.length;i++)if(p[i]<p[i-1]){
  if(i-last<prev||p[i-1]-p[i]!==1)throw Error("marginal");
  c[i-last]++;prev=i-last;last=i;
 }
 return {ini:p[0],cost:c};
}
const A=Array.from({length:4},(_,a)=>profile(1,a,0));
const B=Array.from({length:3},(_,a)=>Array.from({length:3},(_,b)=>profile(2,a,b)));
const E=[[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]],Mat=[];
function mat(j,used,mask){
 if(j===12){Mat.push([mask,used]);return;}
 mat(j+1,used,mask);let [u,v]=E[j];if(!(used>>u&1)&&!(used>>v&1))mat(j+1,used|(1<<u)|(1<<v),mask|(1<<j));
}mat(0,0,0);
const top=Array(13).fill(-1);
for(let a=0;a<4096;a++){
 let deg=Array(8).fill(0),ac=0;
 for(let j=0;j<12;j++)if(a>>j&1){ac++;let [u,v]=E[j];deg[u]++;deg[v]++;}
 let best=0;
 for(let [m,used] of Mat){if(m&a)continue;
  let init=ac,d=Array(7).fill(0);
  const add=z=>{init+=z.ini;for(let i=1;i<7;i++)d[i]+=z.cost[i];};
  for(let i=0;i<8;i++)if(!(used>>i&1))add(A[deg[i]]);
  for(let j=0;j<12;j++)if(m>>j&1){let [u,v]=E[j];add(B[deg[u]][deg[v]]);}
  let b=28,loss=0;
  for(let i=1;i<7;i++){let k=Math.min(d[i],Math.floor(b/i));b-=i*k;loss+=k;}
  best=Math.max(best,init-loss);
 }
 top[ac]=Math.max(top[ac],best);
}
if(Mat.length!==108||top.join()!=="14,14,14,15,15,15,14,14,14,13,12,12,12")
 throw Error("ceiling");
```

Note that the score ceiling is for the restricted policy, *not* the full connected graph. To reach 16, a policy must either interleave an internal edge with its external probes before the matching reduction, or retain a residual skeleton more complex than isolated vertices and single links. The result is an exact obstruction to one natural next strategy, not a global no-go.

## Three archive transfers
- [Petersen six-matching blind spot](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/harborth-petersen-six-matching-energies-miss-the-branched-exit.md): motivates testing a matching-based decomposition rather than assuming all interfaces survive.
- [Tetrahedral five-port Boolean completion](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/heraclitus_tetrahedral_petersen_five_port_boolean_completion_20261215.md): requires the actual named remaining ports for completing a smaller host.
- [Petersen parity fibers and matching fault budgets](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/petersen-charge-parity-walsh-and-matching-fault-budgets.md): distinguishes an affine shadow from the adversarial expense of a physical query.
