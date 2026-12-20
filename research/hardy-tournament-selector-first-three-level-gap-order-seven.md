# Seven vertices are necessary and sufficient for a three-level tournament selector gap

Put gain +1 on every arc of a tournament and give each arc price one at each of mod 2, 4, and 8. For **every tournament on at most six vertices** a single vertex potential attains all three separate maximum match counts. At **seven** this can fail.

Start with the transitive order 0,…,6 and reverse exactly (0,5), (0,6), (1,2), and (1,5). Separate match maxima are (12,12,11), but the best joint match sum is 34 rather than 35. The optimal common score vectors are precisely (12,12,10) and (12,11,11). With vertex 0 fixed at zero, there are two and five fine potentials achieving these vectors, respectively. Representatives are (0,5,5,6,6,7,7) and (0,1,1,1,2,2,2). There are 21 arcs, so the corresponding optimal costs are 28 separate and 29 common.

This extends [Euclid's all-orders balanced-cut characterization and five-vertex census](https://github.com/eliottcassidy2000/abstract-structures/blob/652ce09c17dbec86475a9ce98fefc39402ab68b5/abstract-concepts/tournament-selector-balanced-sandwich-mod-four-eight.md). Importantly the obstruction at seven is **between mod 4 and mod 8**, not a failure to attain the mod-2 cut bound in a common optimum. This is a finite all-arc-+1 selector result, not integral descent or an assertion about unrestricted labels.

## Replay

A shift by a common residue leaves all arc differences unchanged, so use a single representative with z_0=0. Relabeling also preserves all scores, so for n≤6 enumerate one tournament per vertex-permutation orbit. Under the lexicographic pair ordering, bit 1 means the standard arc is reversed; the seven-vertex example is integer 624.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const permutations=a=>a.length?a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
function setup(n){
  const pair=[];
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)pair.push([a,b]);
  const T=[];
  for(let t=0;t<8**(n-1);t++){
    const z=[0];for(let i=1;i<n;i++)z[i]=(t>>(3*(i-1)))&7;
    let s=0,a=0,b=0,c=0,d=0;
    pair.forEach(([i,j],k)=>{
      const v=(z[j]-z[i])&7,p=1<<k;
      if(v&1)s++;
      if((v&3)===1)a|=p;if((v&3)===3)b|=p;
      if(v===1)c|=p;if(v===7)d|=p;
    });
    T.push([s,a,b,c,d]);
  }
  return {pair,T};
}
function check(T,q){
  const M=[0,0,0];let joint=-1,F={};
  for(const [s,a,b,c,d] of T){const v=[s,pop(a&~q)+pop(b&q),pop(c&~q)+pop(d&q)];
    for(let i=0;i<3;i++)M[i]=Math.max(M[i],v[i]);
    const total=v[0]+v[1]+v[2];
    if(total>joint){joint=total;F={};}
    if(total===joint)F[v]=(F[v]??0)+1;
  }
  return {M,joint,F};
}
const count=[];
for(let n=1;n<=6;n++){
  const {pair,T}=setup(n), seen=new Uint8Array(1<<pair.length);
  const id=new Map(pair.map(([a,b],i)=>[a*n+b,i]));
  const P=permutations(Array.from({length:n},(_,i)=>i)).map(p=>pair.map(([a,b])=>
    [id.get(Math.min(p[a],p[b])*n+Math.max(p[a],p[b])),+(p[a]>p[b])]));
  let classes=0;
  for(let q=0;q<seen.length;q++)if(!seen[q]){
    for(const tr of P){let w=0;tr.forEach(([k,sgn],i)=>w|=(((q>>k)&1)^sgn)<<i);seen[w]=1;}
    classes++;
    const {M,joint}=check(T,q);
    if(M.reduce((x,y)=>x+y,0)!==joint)throw Error("early gap");
  }
  count.push(classes);
}
if(String(count)!=="1,1,2,4,12,56")throw Error("orbit census");
const z=check(setup(7).T,624);
if(String(z.M)!=="12,12,11"||z.joint!==34||z.F["12,12,10"]!==2||z.F["12,11,11"]!==5)
  throw Error("seven-vertex example");
```
