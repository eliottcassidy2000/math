# Four lies need 21 adaptive tetrahedral reads

In the [tetrahedral probe model](https://github.com/eliottcassidy2000/abstract-structures/blob/34343a6526455caba6b1df2d4773edcaf69b879b/research/pascal-tetrahedron-replica-resource-exact-fixed-law.md), give each vertex one incidence address and each edge four physical equality addresses. For four adversarial lies, the exact adaptive worst-case budget is **21**. The fixed budget is [26](https://github.com/eliottcassidy2000/math/blob/316d0b865a091efca3ae94c211ecaff848b1d463/research/gilbreath-pascal-tetrahedron-fixed-arbitrary-lie-budget.md). Separately, for any t≥3 and one vertex layer, the adaptive budget is **at least 5t**, regardless of how many equality addresses are available. In particular the known three-lie lower bound of 15 has a short proof without search.

## All-no path and the last flipped reply

Use genuine incidence queries (complement the triple probes if needed). On the all-no path, eliminating an edge takes t+1 selected tests whose true answers on that edge are yes. If s of the four vertex probes have been used, those probes supply 3s such disagreements across all six edges. In testing a budget at most 5t−1 there is always a live edge: killing all six would cost at least 6(t+1)−2s≥6t−2>5t−1.

For a live edge, exclude its own incidence contributions when counting disagreements to the five eliminated edges. If only three vertices were read, every edge is incident to at least one of them; if all four were read, it is incident to two. With zero, one or two vertices we can just use zero as the lower bound. Thus the total query count is at least 5(t+1)−2s+max(0,s−2). To fit 5t−1 it must be exactly 5t−1 with all four vertex probes, t−1 equality probes on each eliminated edge, and no equality probes on the survivor.

Now flip only the last answer from no to yes. At least one of the five eliminated edges was hit by that last query (an equality query hits one, and a vertex query hits three). It returns to the live list. The old survivor had exactly two disagreements on the all-no path and now has at most three, so it still survives when t≥3. Both are consistent at terminal depth, a contradiction.

## Exact four-lie replay

The recurrence tracks each edge's remaining error allowance and the remaining physical multiplicities. It checks both replies of any candidate next query. A sphere-volume obstruction counts all remainable transcripts in a depth-q binary tree. A second obstruction checks any two live edges: if the number of remaining addresses separating them is no greater than the sum of their remaining allowances, an adversary can allocate those disagreements between them and answer the same transcript for both on any adaptive path. Both prunings are necessary conditions only. Rejection at 20 and acceptance at 21 are enough for the exact result. The script also rejects 17–19 if left in the list.

```js
function solver(t,qs){
const E=[3,5,6,9,10,12],M=[1,2,4,8,16,32,...[7,11,13,14].map(x=>E.reduce((a,e,i)=>a|((x&e)===e?1<<i:0),0))], E0=64;
const mask=Array.from({length:16},(_,i)=>1<<i);
const pc=Array.from({length:64},(_,i)=>i.toString(2).replaceAll("0","").length);
const V=Array.from({length:50},(_,q)=>Array.from({length:t+1},(_,k)=>{let a=1,b=1;for(let i=1;i<=Math.min(q,k);i++){a=a*(q-i+1)/i;b+=a;}return b;}));
const S=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>M.map((m,u)=>((m>>i)^(m>>j))&1?u:-1).filter(u=>u>=0)));
const B=t+2,bs=Array.from({length:6},(_,i)=>B**i),base=B**6,rs=Array.from({length:10},(_,i)=>(t+1)**Math.min(6,i)*2**Math.max(0,i-6)), rbase=rs[9]*2;
const rstart=rbase-1,start=base-1, memo=new Map();let depth=0;
function can(z,R,q){
 let w=0,n=0,y=z,lie=[];for(let i=0;i<6;i++){const d=y%B;y=(y-d)/B;lie[i]=d;if(d){n++;w+=V[q][d-1];}}
 if(n<=1)return true;
 if(q===0||w>2**q)return false;
 const key=z+base*(R+rbase*q); if(memo.has(key))return memo.get(key);
 let slots=rs.map((e,i)=>Math.floor(R/e)%(i<6?t+1:2));
 for(let i=0;i<6;i++)if(lie[i])for(let j=i+1;j<6;j++)if(lie[j]){let p=0;for(const u of S[i][j])p+=slots[u];if(p<lie[i]+lie[j]-1){memo.set(key,false);return false;}}
 let opts=[];
 for(let u=0;u<10;u++)if(slots[u]){
  let a=z,b=z,wa=0,wb=0,delta=false;
  for(let i=0;i<6;i++)if(lie[i]){
   let d=lie[i],lo=d>1?V[q-1][d-2]:0,hi=V[q-1][d-1];if((M[u]>>i)&1){b-=bs[i];wa+=hi;wb+=lo;}else{a-=bs[i];wa+=lo;wb+=hi;}
  }
  if(Math.max(wa,wb)<=2**(q-1))opts.push([Math.max(wa,wb),u,wa>wb?a:b,wa>wb?b:a]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(let [,u,a,b] of opts)if(can(a,R-rs[u],q-1)&&can(b,R-rs[u],q-1)){memo.set(key,true);return true;}
 memo.set(key,false);return false;
}
for(const q of qs){const now=Date.now(),r=can(start,rstart,q);console.log({t,q,r,ms:Date.now()-now,memo:memo.size});if(r)break;}
}
solver(4,[17,18,19,20,21]);
```

Output with the listed depths: false, false, false, false, true. This is recovery inside a known named component with the stated multiplicities, not an assertion about actual prime gaps.
