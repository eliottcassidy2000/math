# A 154-node independent replay of the 17-parent ceiling

The [full width-17 result](https://github.com/eliottcassidy2000/math/blob/61fc086696dfed5da1e104a366c59843c2cf2163/research/erdos151_exact_support_width_17_20261214.md) gives the exact maximum 41 for triangle-free K₂,₃-free graphs on 17 vertices. Here is a short second replay of the 42-edge exclusion starting from the [degree-profile reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/c46bb7d7f505592d33474d80a0acc763c76f7d6c/abstract-concepts/open-wedge-constraint-matching/seventeen-parent-support-ceiling.md): there would have to be sixteen degree-five vertices and one degree-four vertex. This note does not independently reproduce the preliminary degree-profile reduction.

Choose a degree-five root not adjacent to the degree-four vertex. Its five neighbors are independent and all degree five. Each of the eleven other vertices has a subset of root-neighbor labels of size at most two, and every pair occurs at most once. Counting the 20 contacts there are only two cases:
- all ten pairs and an empty label;
- nine pairs and two singletons, the singletons being the two labels of the missing pair (each label has total multiplicity 4).

There are just **five** marked shapes: two positions for the degree-four vertex in the first case (double or empty), three in the second (singleton, a double meeting the missing pair, or a double disjoint from it). A shell edge requires disjoint labels; for doubled sites this is exactly Petersen adjacency. Then process the unprocessed site with fewest eligible ways of finishing its degree, choosing all still-needed edges of that vertex at once. Inserting uv immediately checks for an existing common neighbor of u and v (a triangle) and for a newly created third common neighbor of (u,w) or (v,w), where w is respectively an old neighbor of v or u. These are the only changed codegrees. For the two root cases the replay visits **83 and 71** states, with no leaf completion in either case. Clebsch plus a leaf has 41 edges, since all new codegrees involving the leaf are at most one and none of the old pairs gains a common neighbor.

This brings the cap-two support ceiling to width 17 using only two labeled shell shapes once the degrees are known; it does not show that the general marked #151 host is recoverable from such charts.

```js
console.log((()=>{
 const sets=[]; for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)sets.push((1<<a)|(1<<b));
 const charts=[[...sets,0],[...sets.slice(1),1,2]];
 const out=[];
 for(const labels of charts){
  let n=17,A=new Uint32Array(n),d=new Int8Array(n);let attempts=0,valid=0,example=null;
  function add(i,j){A[i]^=1<<j;A[j]^=1<<i;d[i]++;d[j]++}
  function del(i,j){A[i]^=1<<j;A[j]^=1<<i;d[i]--;d[j]--}
  function pop(x){let c=0;while(x){c++;x&=x-1}return c}
  for(let i=1;i<=5;i++)add(0,i);
  labels.forEach((m,j)=>{for(let b=0;b<5;b++)if(m>>b&1)add(b+1,j+6)});
  function ok(i,j){
   if(A[i]&A[j])return false;
   let x=A[i];while(x){const b=x&-x,xr=31-Math.clz32(b);x^=b;if(pop(A[xr]&A[j])>=2)return false}
   x=A[j];while(x){const b=x&-x,xr=31-Math.clz32(b);x^=b;if(pop(A[xr]&A[i])>=2)return false}
   return true;
  }
  for(const low of (labels[10]===0?[6,16]:[6,10,15])){
   const target=Array.from({length:n},(_,i)=>i===low?4:5);
   function dfs(mask){
    attempts++;
    if(!mask){valid++;example??=Array.from(A);return;}
    let best=-1,bd,bc,s=1e6;
    for(let i=6;i<n;i++)if(mask>>i&1){
     const d0=target[i]-d[i];let cand=[];
     for(let j=6;j<n;j++)if(i!==j&&(mask>>j&1)&&d[j]<target[j]&&((labels[i-6]&labels[j-6])===0)&&ok(i,j))cand.push(j)
     if(d0<0||cand.length<d0)return;
     let ways=1;for(let r=0;r<d0;r++)ways=ways*(cand.length-r)/(r+1);
     if(ways<s){best=i;bd=d0;bc=cand;s=ways;}
    }
    function choose(at,count){if(!count){dfs(mask^(1<<best));return;}
     for(let a=at;a+count<=bc.length;a++){let j=bc[a];if(ok(best,j)){add(best,j);choose(a+1,count-1);del(best,j)}}
    }
    choose(0,bd)
   }
   dfs(((1<<17)-1)^63);
  }
  out.push({labels,attempts,valid,example})
 }
 return out
})());
```
