# Exact three-erasure and high-redundancy guard budgets at gap cap 12

Start with the [32 oriented 165-site cap-12 templates](https://github.com/eliottcassidy2000/math/blob/054dceb648719ffa06a911d8673dde2e9dbc0dc9/research/heraclitus_gap_twelve_minimal_guards_and_starts_through_10e37.md). Keep parity and the old wheel through 61; choose either of the two old start classes allowed for each template. Price additional odd primes to ensure every omitted even point, in the interior and both 12-unit collars, has at least t distinct checked divisors. The certificate then survives t−1 erased odd-prime checks. This is the cap-12 analogue of the [cap-eight many-erasure budget](https://github.com/eliottcassidy2000/each-problem/blob/bc3a0c866fa24dda7f602183657514fd752c8e67/gilbreath/gap-eight-many-erasure-guard-budget.md).

| Number of templates | Exact additional primes at t=4 | Exact additional primes for every t≥5 | First saturation |
|---:|---:|---:|---:|
| 4 | 688 | 381t−836 | 4 |
| 12 | 687 | 381t−837 | 4 |
| 12 | 688 | 381t−837 | 5 |
| 4 | 687 | 381t−838 | 5 |

No template reaches its linear lower bound at t=3. The t=3 exact costs are not claimed. In particular three erased checks cost either 687 or 688 new primes, not just four copies of the ordinary 14-prime guard.

## Counting and saturation

Each template has 381 omitted even points on [-12,1078]. One prime can contribute one allowable residue class of omitted sites; a class used by a marked point is forbidden. Every prime p>545 can only give singletons: it cannot divide a nonzero even difference of size at most 1090. Such a prime can be assigned freely to any omitted point and never hits a marked point there. There are exactly 82 sharing primes above 61 on each template.

Write M_p for the maximum allowed group size at p. The maximum credit against the initial 381t incidences is C=Σ_{p≤61, p odd} M_p + Σ_{p>61,M_p≥2}(M_p−1). Old primes are free; every shared added prime costs one slot that would otherwise furnish a singleton. One may choose all useful congruences simultaneously by CRT. The lower bound 381t−C is attained iff all maximum groups can be packed at capacity t on every named site. Choosing a group may exceed a site's useful capacity, but each excess incidence loses one unit against C. Skipping a sharing prime loses M_p−1; substituting a valid singleton witnesses the very same zero saving. Unmet slots can always be supplied by fresh singleton primes.

The finite search spends at most one unit of loss, so at every prime groups shorter than M_p−1 can be ignored. For any fixed choices the loss can be charged in any order: at each site just its first t incidences are useful, so the cumulative useful count is order-independent. Propagate the most constrained prime first, maintaining remaining capacity at every named site. At t=4 exactly the 16 nonsaturating templates are feasible with loss one and not zero; at t=5 all are feasible with zero loss. A packing valid at five remains valid at all larger t. The complete search uses at most 224 recursion nodes per template for the four budget tests together (not counting construction of the public template list).

This is a cost of strengthening a start progression. It does not assert marked-site primality or raise the finite-height exclusion, and it distinguishes choosing the better old phase from guaranteeing redundancy for both phases.

## Replay

Insert the following after the upstream template census has populated its map `ext`; place it in a function returning the final histogram if also using the upstream report.
```js

const pp=Array.from({length:550},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const mod=(x,p)=>(x%p+p)%p;
let out=[];
for(const S of ext.values()){
 const M=new Set(S),O=Array.from({length:546},(_,i)=>2*i-12).filter(x=>!M.has(x));
 let P=[],W=[];
 for(const p of pp.filter(p=>p>2&&p<=545)){
  const marks=new Set(S.map(x=>mod(x,p))),groups=Array.from({length:p},()=>[]);
  O.forEach((x,j)=>{const r=mod(x,p);if(!marks.has(r))groups[r].push(j);});
  const valid=groups.filter((g,r)=>!marks.has(r)),m=Math.max(...valid.map(g=>g.length));
  if(p<=61||m>=2)(p<=61?W:P).push([p,m,valid.filter(g=>g.length>=m-1)]);
 }
 const base=W.reduce((z,[p,m])=>z+m,0),sav=P.reduce((z,[p,m])=>z+m-1,0);

 const bank=[...W,...P].sort((x,y)=>x[2].length-y[2].length);
 let nodes=0;
 function feasible(t,B){
  const cap=O.map(()=>t);
  function go(list,b){
   if(++nodes>3e6)throw Error("too many nodes");
   if(!list.length)return true;
   let pick=null,next=[];
   for(const h of list){
    const [p,m,G]=h;
    const R=[];
    for(const g of G){
      const q=g.filter(j=>cap[j]>0),loss=m-q.length;
      if(loss<=b)R.push([q,loss]);
    }
    if(!R.length)return false;
    if(!pick||R.length<pick[1].length){if(pick)next.push(pick[0]);pick=[h,R];}
    else next.push(h);
   }
   for(const [q,loss] of pick[1].sort((a,b)=>a[1]-b[1]||a[0].reduce((s,j)=>s+16**(-cap[j]),0)-b[0].reduce((s,j)=>s+16**(-cap[j]),0))){
    for(const j of q)cap[j]--;
    const yes=go(next,b-loss);
    for(const j of q)cap[j]++;
    if(yes)return true;
   }
   return false;
  }
  return go(bank,B);
 }
 const t4=feasible(4,0),t3=feasible(3,0),t5=feasible(5,0),one=t4||feasible(4,1);
 if(!t5||t3||!one||O.length!==381||P.length!==82)throw Error("census");
 const key=[base+sav,t4?4:5].join(",");
 out.push([key,nodes]);
}
const hist={};for(const [k,n] of out){if(n>224)throw Error('node count');hist[k]=(hist[k]??0)+1;}
const expect={"836,4":4,"837,4":12,"837,5":12,"838,5":4};
if(Object.keys(hist).length!==4||Object.keys(expect).some(k=>expect[k]!==hist[k]))throw Error('histogram');
console.log(hist);
```
