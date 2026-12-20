# The all-weight-five 19-lane branch is exhausted

[Euler's histogram filter](https://github.com/eliottcassidy2000/math/blob/ebd931cf5b025270efe15b09f89a34444bd1d041/research/euler-elliptic-nineteen-lane-all-five-histograms.md) leaves six possible lane-degree distributions. The [no-singleton case](https://github.com/eliottcassidy2000/math/blob/1b75a0469595cfad578789cd2ac5296226d6348e/research/elliptic-nineteen-lane-all-five-no-singletons-excluded.md) and [three-singleton case](https://github.com/eliottcassidy2000/math/blob/94d3efd171c6eee40c3381d01362b196060a458a/research/euler-elliptic-nineteen-lane-all-five-three-private-excluded.md) are already excluded. The remaining four are now excluded by the exact replay below. Thus every remaining 19-lane candidate is mixed, with one through four weight-five supports and the other rows of weight six.

## The incidence reduction

Between two different rows there can be at most one common lane. A singleton assigns a named row; two singletons cannot have the same name because the lane vectors must be distinct. By relabeling, fix the singleton set S={0,…,k−1}. If there is a degree-four lane Q, fix its four names up to the stabilizer of S, i.e. choose one representative at each possible intersection size with S. Write L for the unused pair graph, disjoint from all six pairs in Q. The remaining four histograms have L of size 2, 1, 1, 0 respectively. Enumerate L up to permutation preserving S and Q. This is done by its active-vertex adjacency and colors (the two membership bits for S and Q); an isomorphism extends to the inactive vertices because their color multiplicities are then forced.

For each row i put s_i=1[i in S], q_i=1[i in Q], l_i=degree_L(i). Its triangle degree is forced to be 3+s_i−2q_i−l_i: subtract the lane-count equation (weight five) from its count of distinct used row pairs, 8−l_i. The pair lanes are simply the edges not in L, not in Q and not used by the chosen triangles. Thus it remains to enumerate edge-disjoint triangles with those nine quotas, no other lane decisions.

The replay uses the least row of positive remaining quota, matches its eligible neighbors in disjoint pairs, then proceeds to the next row. All permutations within that matching are avoided by increasing order of the lesser neighbor in each pair. This is complete for each fixed colored leave. Test named outside distances on the resulting lane columns. Selectors of sizes four through nine alone already reject every board (the test sequence covers exactly these sizes). The intermediate column counts distinct labeled completions for the fixed representatives, not isomorphism classes of full lane banks.

    (singletons,pairs,triangles,quadruples)  completions  pass selectors of size 8,9  pass all tested
    (1,10,8,0)                             24900        12240                      0
    (1,11,6,1)                               228            0                      0
    (2, 8,9,0)                             23520        18480                      0
    (2, 9,7,1)                               360          360                      0

```js
function canonicalLeave(L,K,Q){
 const active=[...new Set(L.flat())].sort((a,b)=>a-b),color=v=>+(v<K)*2+(Q>>v&1);
 let best=null;
 function walk(u,used,order){
  if(u===active.length){
   let pairs=L.map(([i,j])=>{let a=order.indexOf(i),b=order.indexOf(j);return 9*Math.min(a,b)+Math.max(a,b)}).sort((a,b)=>a-b);
   let k=order.map(color).join("")+":"+pairs.join(",");
   if(best===null||k<best)best=k;return;
  }
  for(let j=0;j<active.length;j++)if(!(used>>j&1))walk(u+1,used|(1<<j),[...order,active[j]]);
 }
 walk(0,0,[]);return best;
}

const pc=x=>{let p=0;for(;x;x&=x-1)p++;return p},par=Uint8Array.from({length:512},(_,i)=>pc(i)&1);
const E=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)E.push([i,j]);
const sel=[511,...Array.from({length:9},(_,i)=>511^(1<<i)),...Array.from({length:512},(_,i)=>i).filter(i=>pc(i)>=4&&pc(i)<=7)];
function run(k,q4,l){
let Qm=[];for(let x=0;x<512;x++)if(pc(x)===4)Qm.push(x);
if(!q4)Qm=[0];else {let used=[];Qm=Qm.filter(x=>{let i=pc(x&((1<<k)-1));if(used[i])return false;used[i]=1;return true});}
let count=0,surv=0,good=0,witness,table=[];
for(const Q of Qm){let c0=count,s0=surv;
let skips=[];
for(let i=0;i<36;i++)if(l>=1)for(let j=i+1;j<36;j++)if(l===2)skips.push([E[i],E[j]]);else{}
if(l===1)skips=E.map(e=>[e]);
if(l===0)skips=[[]];
let orbit=new Set();
for(let leave of skips){
 if(leave.some(([i,j])=>(Q>>i&1)&&(Q>>j&1)))continue;
 let key=canonicalLeave(leave,k,Q);if(orbit.has(key))continue;orbit.add(key);
 let A=Array.from({length:9},(_,i)=>511^(1<<i)),t=Array.from({length:9},(_,i)=>3+(i<k?1:0)-2*(Q>>i&1));
 for(let i=0;i<9;i++)if(Q>>i&1)A[i]&=~Q;
 for(let [i,j] of leave){A[i]^=1<<j;A[j]^=1<<i;t[i]--;t[j]--;}
 if(t.some(x=>x<0))continue;
 let T=[];
 function replay(){
  count++;
  let C=[...T,...Array.from({length:k},(_,i)=>1<<i)];if(Q)C.push(Q);
  for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)if(A[i]>>j&1)C.push((1<<i)|(1<<j));
  for (let it=0;it<sel.length;it++){let x=sel[it],odd=0,mi=new Uint8Array(9);
   for(let v of C)if(par[x&v]){odd++;for(let w=v;w;w&=w-1)mi[31-Math.clz32(w&-w)]++;}
   for(let i=0;i<9;i++)if(odd-mi[i]<4)return;
   if(it===9)surv++;
  }
  good++;witness=C;
 }
 function next(){
  let i=t.findIndex(x=>x>0);if(i<0){replay();return}
  let N=[];for(let j=i+1;j<9;j++)if(t[j]&&A[i]>>j&1)N.push(j);
  if(N.length<2*t[i])return;
  function step(k,remain,blocked){
   if(!remain){next();return}
   if(N.length-k-pc(blocked&~((1<<k)-1))<2*remain)return;
   for(let a=k;a<N.length;a++)if(!(blocked>>a&1)){let j=N[a];if(!t[j])continue;
    for(let b=a+1;b<N.length;b++)if(!(blocked>>b&1)){let m=N[b];if(!t[m]||!(A[j]>>m&1))continue;
     A[i]^=(1<<j)|(1<<m);A[j]^=(1<<i)|(1<<m);A[m]^=(1<<i)|(1<<j);
     t[i]--;t[j]--;t[m]--;T.push((1<<i)|(1<<j)|(1<<m));
     step(a+1,remain-1,blocked|(1<<a)|(1<<b));T.pop();t[i]++;t[j]++;t[m]++;
     A[i]^=(1<<j)|(1<<m);A[j]^=(1<<i)|(1<<m);A[m]^=(1<<i)|(1<<j);
    }
   }
  }
  step(0,t[i],0);
 }
 next();
}
table.push([Q,count-c0,surv-s0]);
}
return {k,q4,l,count,surv,good,witness,table};
}
console.log([[1,0,2],[1,1,1],[2,0,1],[2,1,0]].map(v=>run(...v)));
```

This reuses the archive's [named reference matching](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) and [two-erasure affine-line board](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md) with opposite roles: reconstruct a named leave from its occupancy, then reject its projections rather than counting only the fills. The [three-erasure Golay puncture](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) is logically separate; no Golay assumption enters this all-five exclusion. The overall minimum remains 19 or 20.
