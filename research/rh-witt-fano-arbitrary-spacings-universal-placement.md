# A universal labeling for the first Fano triple, at arbitrary spacings

The [arithmetic progression deadline](https://github.com/eliottcassidy2000/each-problem/blob/3d5e00b49315a2bca03fe5c8baa520e0dbd5f0e0/rh/witt-fano-three-channel-first-triangle-deadline.md) comes from when the first directed triangle enters the weighted cutoff in the seven-point three-channel Fano chart. For any ordered weights w_1≤⋯≤w_7, the exact latest possible first discrepancy is
    min(w_1+w_2+w_6, w_1+w_3+w_5, w_2+w_3+w_4).
One and the same set of 168 labeled placements attains this optimum for **every** choice of spacings. Other placements may tie depending on the spacings. This is about the first triple, not cancellation of all higher interactions.

Proof by the following finite census. In a placement keep only rank triples that are coordinatewise minimal among the directed triangles, writing each triple in increasing order. Higher triples cannot lower the minimum for sorted weights. There are exactly six profiles:
    123                  2016
    124                  1512
    125,234               336
    125,134               672
    126,134               336
    126,135,234           168
Every triple in the last line coordinatewise dominates some triple in each other line, so its minimum is at least the other line's minimum for every sorted weight tuple. The table also gives the exact number of optimizers by summing all lines whose minimum ties the displayed expression. In the progression case only the last line ties. For irregular spacings a new binding term is possible: when the first gap is especially large, a triangle containing rank 1 can be cheaper than 234 even in the universal placement.

The census below is deterministic on seven labels. It uses the explicit Fano form masks (1,3,6,7,4,5,2) from the linked result:
~~~js
const forms=[1,3,6,7,4,5,2];
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const arc=(i,j)=>parity((j+1)&forms[i]);
const ts=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
  if(arc(i,j)===arc(j,k)&&arc(j,k)===arc(k,i))ts.push([i,j,k]);
function* perm(a){if(!a.length){yield [];return;}
  for(let i=0;i<a.length;i++)
    for(const tail of perm(a.filter((_,j)=>i!==j)))yield [a[i],...tail];
}
const c=new Map();
for(const a of perm([1,2,3,4,5,6,7])){
  const t=ts.map(v=>v.map(i=>a[i]).sort((x,y)=>x-y)).sort();
  const u=t.filter((b,i)=>!t.slice(0,i).some(a=>a.every((v,j)=>v<=b[j])));
  const key=u.map(a=>a.join("")).join(",");
  c.set(key,1+(c.get(key)||0));
}
console.log([...c].sort());
~~~
For a horizon that admits all pairs and no incorrect triple, the exact interval is from w_6+w_7 (inclusive) to the displayed minimum (exclusive). It may be empty. The calculation offers no RH height bound.
