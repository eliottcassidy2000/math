# Ten labeled marks need eighteen fixed chord reads

The unrestricted fixed minimum is **18** for ten distinct named points on a circle. This extends the [nine-mark computation](https://github.com/eliottcassidy2000/math/blob/9500873b6876315f67d178556c152be408c21683/research/littlewood-dark-circle-nine-mark-exact-fixed-bank.md) and the [eight-mark dyadic construction](https://github.com/eliottcassidy2000/math/blob/2246853cc979239501438c4be108821f4a41c094/research/riemann-dark-circle-eight-mark-fixed-bank.md). A wheel attains the bound; no 17-edge bank works. The claim is for fixed pair probes, not unrestricted adaptive probes.

For the lower bound, any vertex of degree at most two can be reflected alone by placing its neighbors on the reflection axis; hence test minimum degree three. Subtracting degree three leaves an excess of four, partitioned in five ways:

| Degrees above three | Candidate labeled graphs after fixing the first neighbor counts | Pass |
| --- | ---: | ---: |
| 7 | 43,197 | 0 |
| 6,4 | 115,287 | 0 |
| 5,5 | 116,287 | 0 |
| 5,4,4 | 267,132 | 0 |
| 4,4,4,4 | 636,610 | 0 |
| Total | 1,188,513 | 0 |

Every tested candidate admits a two-partition grid obstruction. For a proposed row partition, place an edge in the crossing graph if its endpoints are in different rows. The connected components of the crossing graph give the finest possible column partition. The test is exactly that there are at least two rows and columns and every row-component intersection has size at most two. The short degree-three filter checks one explicit family of two-row cuts: if two adjacent cubic vertices have zero or two common neighbors, putting those two vertices on one side gives all crossing components at most two labels from each side.

The graph enumeration fixes the degrees in decreasing order. For vertex zero, all choices of equal-degree neighbors are equivalent under relabeling; keep one subset per possible count vector. No further symmetry assumptions are used. An identifying smaller graph would remain identifying upon adding edges to reach seventeen, so the negative test covers all lower budgets. The **18-edge wheel** works because the anchor star leaves only signs on the nonantipodal points; the rim remains connected after removing any possible antipode, and its edge comparisons determine the signs up to a common reversal.

## Common finite witness model

For every certified grid, take row offsets r/128 and column offsets 10s/128, giving positions (10s−r)/256 and (10s+r)/256 in the two circles; add half to both for a second occupant. All placements are on the same 256-position uniform zero-phase clock. If a genuine least clock period is required, alter the mass at a single zero phase on the 512-site even alternating wave. This changes neither the wave nor its mode energy, and therefore changes none of the leading singleton and pair responses, but makes the material period 512.

## Exact replay

```js

function ambiguity(n,E){
 const N=1<<n, all=N-1, nb=Array(n).fill(0), pop=Array(N).fill(0), id=new Map();
 for(let i=0;i<n;i++)id.set(1<<i,i);
 for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
 for(let [i,j] of E){nb[i]|=1<<j;nb[j]|=1<<i}
 const A=E.some(([i,j])=>pop[nb[i]]===3&&pop[nb[j]]===3&&pop[nb[i]&nb[j]]!==1);if(A)return true;
 function valid(parts){
  const rows=Array(n);parts.forEach(r=>{for(let u=r;u;u&=u-1)rows[id.get(u&-u)]=r});
  let rest=all,components=0;
  while(rest){
   let c=0,f=rest&-rest;rest^=f;components++;
   while(f){const v=f&-f;f^=v;c|=v;let i=id.get(v),z=nb[i]&~rows[i]&rest;f|=z;rest^=z}
   for(let r of parts)if(pop[r&c]>2)return false;
  }
  return components>1;
 }
 for(let a=1;a<N-1;a+=2)if(valid([a,all^a]))return true;
 const parts=[];
 function walk(i){
  if(i===n)return parts.length>2&&valid(parts);
  const bit=1<<i;
  for(let k=0;k<parts.length;k++){parts[k]|=bit;const yes=walk(i+1);parts[k]^=bit;if(yes)return true}
  parts.push(bit);const yes=walk(i+1);parts.pop();return yes
 }
 return walk(0);
}
function search(D){
 let n=D.length,E=[],ct=0,pass=0,ex;
 const d=D.slice(), target=D.reduce((a,b)=>a+b)/2;
 function row(i){
   while(i<n&&d[i]===0)i++;
   if(i===n){ct++;if(!ambiguity(n,E)){pass++;ex??=E.map(e=>e.slice())}return}
   let c=d[i];if(c<0)return;d[i]=0;
   function pick(j,k){
     if(k===0){row(i+1);return}
     for(;j<=n-k;j++)if(d[j]){d[j]--;E.push([i,j]);pick(j+1,k-1);E.pop();d[j]++}
   }
   pick(i+1,c);d[i]=c;
 }
 // By relabeling, it suffices that the first vertex has the specified number of neighbors in each other degree class.
 let groups=[...new Set(D.slice(1))].map(x=>D.map((y,i)=>x===y&&i>0?i:0).filter(Boolean));
 function first(g,k){
   if(g>=groups.length){if(!k)row(1);return}
   for(let m=0;m<=Math.min(k,groups[g].length);m++){
     let ends=groups[g].slice(0,m);for(let j of ends){d[j]--;E.push([0,j])}
     first(g+1,k-m);
     for(let j of ends){d[j]++;E.pop()}
   }
 }
 d[0]=0;first(0,D[0]);
 return {D,ct,pass,ex};
}

for(let D of [[7],[6,4],[5,5],[5,4,4],[4,4,4,4]])console.log(search([...D,...Array(10-D.length).fill(3)]));
```
