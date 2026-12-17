# Ten-value depth-two bands: the prime-5 wheel permits switching but fixes the return stride

The [prime-3 theorem](https://github.com/eliottcassidy2000/math/blob/ebed27b016fd2368996357d2d980c987143a5ebe/research/ramanujan-gilbreath-depth-two-residue-permutation-bands.md) gives exact gap periods for two triples each containing every residue. At prime 5, exact gap periodicity is false even with that injectivity, but a fixed **return stride** survives and is enough for the prime cap.

Let L,H be two sets of five positive half-gap values, each containing one of each residue modulo 5. Let U be the larger internal diameter and suppose min(H)−max(L)>2U. Suppose the depth-two outputs in a consecutive-prime run above 5 are all >U and have a common residue modulo 5. Then its length is **O(log(2+max H))**, independent of the starting height. No comparison signs have to be recorded.

## The 72,000 phase graphs

A depth-two cell is >U exactly when the endpoints of its input triple belong to opposite bands. With endpoints opposite, the difference is the cross-band magnitude minus the same-band magnitude. Thus the position of each letter within its own ordered band and the residues of the three letters determine the output residue. The actual magnitudes can be replaced by any well-separated increasing representatives with the same residues for building the graph, but they are retained for computing physical strides.

Use states (first letter, second letter, residue of the first prime), with the last entry one of 1,2,3,4. Append a third letter if the triple is hot, has the named output residue and all four covered prime endpoints are nonzero modulo 5. The graph moves one gap at a time and has at most 400 states. There are 5!²·5 graphs. Their cyclic strongly connected components have three exact shapes:

| vertices | count across all graphs | internal returns |
| ---: | ---: | --- |
| 4 | 460,800 | one directed cycle of length 4 |
| 8 | 12,800 | one directed cycle of length 8 |
| 15 | 6,400 | one fork with two length-8 returns, using exactly the same multiset of physical letters |

For the fork, there is exactly one state with two internal outgoing edges, every other state has just one, and both branches first return to that fork after eight steps. The multiset test is symbolic in the letter indices, so equality holds for every actual choice of the ten gap sizes, not because of accidental equality in the test representatives. A path in the condensation graph meets at most three cyclic components and makes at most twenty one-way transitions between components.

## Why equal return sums suffice

In a simple cycle, use any fixed state as the marked return. In a fork, use the common fork. A path inside a fork may concatenate the two words arbitrarily, but each return takes eight steps and crosses exactly the same total gap. The actual prime checkpoints at those returns thus form one arithmetic progression, of stride at most 16 max(H). The incomplete visits before and after the marked returns are bounded by a constant. For a prime progression of m distinct terms with stride A, every prime at most floor(m/2) divides A: otherwise that residue occurs at least twice, whereas at most one of those terms could equal the prime itself. The primorial bound gives m=O(log(2+A)). Summing over the at most three cyclic pieces proves the result. This is not a result about arbitrary Gilbreath runs or the prime-2 wall.

**Genuinely different gap words.** For L=(1,2,3,4,5), H=(21,22,23,24,25), common output residue 0, the state (2,23;3) has these two legal appended gap words:
```
22,1,2,23,24,3,2,23
24,3,2,23,22,1,2,23
```
Each returns to the same state with half-gap sum 100. Their arbitrary concatenations need not be periodic; the return boundary stride is nevertheless 200. This example is a wheel trace, not a claimed consecutive-prime witness.

## Complete replay

```js
const calc = function(V,r){
 const W=5,n=400,E=Array.from({length:n},()=>[]),en=(i,j,s)=>(i*10+j)*4+s-1;
 for(let i=0;i<10;i++)for(let j=0;j<10;j++)for(let k=i<5?5:0;k<(i<5?10:5);k++){
 if(Math.abs(Math.abs(V[i]-V[j])-Math.abs(V[j]-V[k]))%5!==r)continue;
 for(let s=1;s<5;s++){const ns=(s+2*V[i])%5,t=(ns+2*V[j])%5,u=(t+2*V[k])%5;if(ns&&t&&u)E[en(i,j,s)].push(en(j,k,ns));}}
 const index=new Int32Array(n).fill(-1),low=new Int32Array(n),live=new Uint8Array(n),id=new Int32Array(n),C=[],st=[];let ticks=0;
 function dfs(i){index[i]=low[i]=ticks++;st.push(i);live[i]=1;for(const j of E[i]){if(index[j]===-1){dfs(j);low[i]=Math.min(low[i],low[j]);}else if(live[j])low[i]=Math.min(low[i],index[j]);}if(low[i]===index[i]){const c=[];for(;;){let j=st.pop();live[j]=0;id[j]=C.length;c.push(j);if(i===j)break;}C.push(c);}}
 for(let i=0;i<n;i++)if(index[i]===-1)dfs(i);
 
let cy=0, br=0,nc=0,maxC=0,maxB=0;const sizes={},dag=C.map(()=>new Set()),isC=[];
for(let t=0;t<C.length;t++){const c=C[t];for(const v of c)for(const j of E[v])if(id[j]!==t)dag[t].add(id[j]);
 if(c.length===1&&!E[c[0]].includes(c[0])){isC[t]=0;continue;}
 isC[t]=1;cy++;sizes[c.length]=(sizes[c.length]??0)+1;
 const choices=x=>E[x].filter(j=>id[j]===t);
 const fork=c.filter(x=>choices(x).length>1);
 if(!fork.length){if(c.length!==4&&c.length!==8)throw Error('simple size');continue;}
 br++;if(c.length!==15||fork.length!==1||choices(fork[0]).length!==2)throw Error('fork');
 const b=fork[0],arr=[];
 for(let j of choices(b)){let n=1,z=Array(10).fill(0);z[Math.floor(b/40)]++;
 while(j!==b&&n<=8){z[Math.floor(j/40)]++;n++;j=choices(j)[0];}
 if(j!==b||n!==8)throw Error('walk');arr.push(z.join());}
 if(arr[0]!==arr[1])throw Error('unequal');
}
const memo=[];function bound(i){if(memo[i])return memo[i];const b=[...dag[i]].map(bound);return memo[i]=[isC[i]+Math.max(0,...b.map(x=>x[0])),1+Math.max(0,...b.map(x=>x[1]))];}
return {cy,br,sizes,maxC:Math.max(...C.map((_,i)=>bound(i)[0])),maxInter:Math.max(...C.map((_,i)=>bound(i)[1]))-1};};
function perms(s){
 return s.length===0?[[]]:s.flatMap((x,i)=>perms(s.filter((_,j)=>j!==i)).map(a=>[x,...a]));
}
const P=perms([0,1,2,3,4]), lift=(r,s)=>r.map(x=>s+=1+((x-s-1)%5+5)%5);
let count={},branches=0,k=0,trans=0;
for(const L of P)for(const H of P)for(let r=0;r<5;r++){
 const a=calc([...lift(L,0),...lift(H,100)],r);
 branches+=a.br;k=Math.max(k,a.maxC);trans=Math.max(trans,a.maxInter);
 for(const [n,v] of Object.entries(a.sizes))count[n]=(count[n]??0)+v;
}
if(JSON.stringify(count)!=='{"4":460800,"8":12800,"15":6400}'||
 branches!==6400||k!==3||trans!==20)throw Error('census');
```
