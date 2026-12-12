# One binary digit bounds every triangle-free multipath label chart

Retain any physical edge labels in the Hoffman–Singleton switch-triangle model. Suppose each label compatibility component is a pseudoforest, a barbell, or a triangle-free union of any number of internally disjoint paths between the same two junctions, with trees optionally attached. **Then twice every integral point of the nonnegative rational triangle cone has an integral nonnegative filling.** Equivalently, a half-integral filling always suffices on these charts. The [three-path theorem](https://github.com/eliottcassidy2000/math/commit/5a31550352d123c876842a62bf7e63e12f34c687) needs no doubling. The result here has no bound on the number or lengths of paths, and does not assert that doubling is necessary in an actual Hoffman–Singleton multipath chart.

## Separate paths from junctions

In a triangle-free retained chart the active switch graph has degree at most two. Remove the paths by state-margin elimination; each remaining switch cycle has one variable with integer interval bounds. Its projected label walk traverses whole paths between the two junctions. Any one path has at most two visits **in all the switch-cycle components together**: its transition nearest one fixed junction has exactly one available state in each parity. This counts visits in either direction.

For each path $i$ of length $\ell_i$, write $c_i$ for its row in the circulation matrix, with a sign at the fixed junction A for each visit. For a path of length greater than one, the first interior label reads $-c_i$ (the other interior labels add no new information). As there are at most two visits, the row $c_i$ has at most two nonzero signed units, counted with multiplicity. It can give two entries $\pm1$, one entry $\pm1$ or $\pm2$, or vanish. A direct path of length one has a row $c_0$ of the same kind but no interior label. There can be at most one direct path.

At each departure from a junction the incoming and outgoing path signs there agree, so the two junction label rows are
$$J_A=\tfrac12\sum_i c_i,\qquad J_B=\tfrac12\sum_i(-1)^{\ell_i}c_i.$$
Although written with halves, both rows are integral. These equations follow from counting each visit to a junction once, rather than once for each incident path used by the projected walk.

## Any independent column group has exponent at most two

Select linearly independent circulation columns. Suppose real coefficients $x$ produce integer margins in these columns. Reduce the interior equations modulo $\mathbb Z$. Each two-entry row identifies two variables up to sign; a one-entry row pins its variable modulo 1 or modulo $1/2$. Propagating signs in this graph gives two kinds of components:
- A component touched by a pin or containing an inconsistent sign cycle already has every coordinate in $\tfrac12\mathbb Z$.
- Each other component has one free common value modulo 1, with signs. Over the reals the corresponding signed component vector vanishes on all interior rows.

If there is no direct path, such a signed component vector also vanishes on both junction rows, contradicting independence. If there is a direct path, its contribution to a free component at A is half of a sum of at most two signed units, and is the negative of its contribution at B. It is an integer (because it is an evaluation of the integral junction row), hence it is $0$ or $\pm1$. Independence rules out a free component with zero return and rules out two free components whose returns would be proportional. If there is one free component, its last junction equation has unit coefficient and all other variables are half-integral, so its free value must also be half-integral. This proves the exponent-two bound.

A vertex of the rational feasible box slice has independent free columns, with the other variables fixed at integer ends of their intervals. The calculation therefore proves it is half-integral. Doubling the entire assignment supplies the stated integral filling. Pseudoforests and barbells already admit integer fillings without this step.

## Where the extra digit could arise

The abstract slot model already permits two disjoint column masks with a genuine index-two span for four even paths. For example two compressed columns in the order (A,B, first interiors) are
$$ (1,1,-1,-1,0,0),\quad (3,3,-1,-1,-2,-2). $$
Their half sum is integral but is not an integer combination of the two columns. They arise from the two path words in the replay and respect the two parity slots. This is not a claim that the two cycles lift simultaneously to actual switch states. It shows why the three-path saturation proof alone does not extend with the same conclusion. The replay checks all four- and five-path parity cases and sees only index two among nonsaturated column groups.

This uses [the parity-slot compression](https://github.com/eliottcassidy2000/math/commit/5a31550352d123c876842a62bf7e63e12f34c687), contrasts with [the vertex-cover-two no-dilation theorem](https://github.com/eliottcassidy2000/math/commit/e4547bbf5a95f71128f78af86f6968b66f187ec5) for actual supports, and is distinct from [the saturated triangle lattice with a positive hole](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323).

## Exact small-case replay

```js
function replay(){
function vec(seq,ls,s0){
 let w=0;const v=Array(ls.length+2).fill(0);
 for(let i=0;i<seq.length;i++){
  const x=seq[i],l=ls[x],s=s0*(-1)**w,fw=i%2===0;
  v[i%2]+=s;
  if(l>1)v[2+x]+=s*(-1)**(fw?1:l-1);
  w+=l;
 }
 return v;
}
function columns(ls){
 const m=new Map;
 for(let k=2;k<=2*ls.length;k+=2){
  function dfs(a){
   if(a.length!==k){for(let j=0;j<ls.length;j++)if(a.at(-1)!==j&&a.filter(x=>x===j).length<2)dfs(a.concat(j));return;}
   if(a[0]===a.at(-1)||a.reduce((s,x)=>s+ls[x],0)%2)return;
   for(let phase=0;phase<2;phase++){
    let w=phase,mask=0;
    for(let i=0;i<k;i++){let x=a[i],l=ls[x],e=1<<(2*x+((w+(i%2?l-1:0))%2));if(mask&e){mask=-1;break;}mask|=e;w+=l;}
    if(mask<0)continue;
    const v=vec(a,ls,phase?-1:1);
    const first=v.find(Boolean);if(first<0)for(let i=0;i<v.length;i++)v[i]=-v[i];
    m.set(mask+":"+v,[mask,v,a]);
   }
  }
  dfs([]);
 }
 return [...m.values()];
}
function det(M){if(!M.length)return 1;return M[0].reduce((s,x,i)=>s+(-1)**i*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function test(ls){
 const c=columns(ls), anomalies=[];let tries=0;
 function walk(o,mask,j){
  if(o.length){
   let g=0;
   for(let r=0;r<2**(ls.length+2);r++)if(r.toString(2).replaceAll("0","").length===o.length){
    const M=[];for(let i=0;i<ls.length+2;i++)if(r>>i&1)M.push(o.map(x=>x[1][i]));
    g=gcd(g,det(M));
   }
   if(g>1)anomalies.push([g,o]);tries++;
  }
  for(let i=j;i<c.length;i++)if(!(mask&c[i][0]))walk(o.concat([c[i]]),mask|c[i][0],i+1);
 }
 walk([],0,0);return [ls,c.length,tries,anomalies];
}
const out=[];
for(let k=4;k<=5;k++){
 for(let o=0;o<=k;o++)out.push(test(Array(k-o).fill(4).concat(Array(o).fill(3))));
 for(let o=0;o<k;o++)out.push(test([1].concat(Array(o).fill(3),Array(k-1-o).fill(4))));
}
if(out.flatMap(x=>x[3]).some(y=>y[0]!==2))throw Error("bad torsion");
if(!out[0][3].length)throw Error("abstract index two");
return out.map(([l,c,g,a])=>[l,c,g,a.length]);
}
console.log(replay());
```
