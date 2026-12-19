# Test the integer double overlap, not just its two parents

This is a different join test from [whole-edge mergers of two one-omission histories](./gilbreath-thirteen-single-omission-edges-merge-exactly.md). Here both deletions occur on the same tape. Their first common cell can be cold even when its two named parents are both hot, and one must check the rest of their overlap before claiming a reusable seam.

## Smallest first-contact example and a certified seam

List genuine odd primes in order. Delete original indices e<f with f−e≥2. The merged half-gaps then sit at edited slots e−1 and f−2, using zero-based slots. The first shared cell is over the complete interval between those slots. Its two parents each see only one edit.

In increasing order of the later deleted prime, the first first-contact example with equal hot parents and different heat-count histories is **19 and 37**, with right endpoint 41. The local half-gaps are (3,3,1,5). The left parent cone has rows (3,3,1), (0,2), (2); the right has (3,1,5), (2,4), (2). The parents are both 2, so the first overlap gives 0. But at the next depth there is still a 2 somewhere in the double overlap; an exact equality at first contact is not a certificate for the rest.

The first pair passing the stronger condition (every cell in the double overlap is binary, the edited wall stays cold) with equal hot first parents and different parent heat-count histories is **79 and 131**, with right endpoint 137. The local half-gap word is (5,3,4,2,1,2,1,2,7,5). Each parent is 2 at depth 8, the first common cell is 0, and every cell seeing both merged gaps is binary on the finite tape. This is strictly stronger than demanding the parents themselves be cold.

## Exact-double-overlap packing rule

Take any sequence of nonadjacent omitted primes. Require a cold literal anchored wall for each single deletion. For every successive pair in the sequence, make its standalone double-deletion tape and require that *every* cell seeing both merged gaps is binary. This implies the whole multi-deletion wall is cold:

- A cell seeing exactly two edits sees successive edits from the chosen set. Its full input word is unchanged from the corresponding standalone pair, up to translation.
- A cell seeing three or more edits has two parents each seeing at least two, because deleting one endpoint of its interval removes at most one marked merged gap. Induct on depth.
- An anchored cell seeing at most one edit is from either the genuine or the respective single-deletion tape, checked separately.

The [two-directed-ray rule](./gilbreath-directional-hot-rays-5848-deletion-packing.md) implies the exact-double-overlap condition, so test only ray-rejected pairs with a literal double-deletion replay. On the 302 odd primes below 2,000, this opens 505 of 2,655 ray-rejected candidate adjacencies. Longest-chain length rises from **38 to 51**; the 51-deletion tape independently cools to an all-binary row at depth 16 and has no hot anchored cell. The packing count is optimal for this finite sufficient condition, not an unrestricted maximum or a proof on genuine future primes.

## Exact replay

The first-contact search checks nonadjacent deletion pairs in the given order. The stronger example was also replayed through 1,600; its whole tape cooled by depth 19.
```js
const X=1600,bad=new Uint8Array(X+1),p=[];for(let q=3;q<=X;q+=2)if(!bad[q]){p.push(q);for(let j=q*q;j<=X;j+=2*q)bad[j]=1;}
function rows(w){const A=[w];while(w.length>=2){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));A.push(w);}return A}
let first=null,counts=[0,0];for(let f=3;f+1<p.length&&!first;f++)for(let e=1;e<=f-2;e++){
const word=p.slice(e-1,f+2).filter((_,i)=>i!==1&&i!==f-e+1),g=word.slice(1).map((x,i)=>(x-word[i])/2);
const L=rows(g.slice(0,-1)),R=rows(g.slice(1)),D=g.length-2,l=L[D][0],r=R[D][0];
if(l!==r||l<2)continue;counts[0]++;const lt=L.map(a=>a.filter(x=>x>1).length),rt=R.map(a=>a.filter(x=>x>1).length);if(JSON.stringify(lt)===JSON.stringify(rt))continue;
const all=p.filter((_,i)=>i!==e&&i!==f);let w=all.slice(1).map((x,i)=>(x-all[i])/2),h=0,n=0;
let z=[];while(w.some(x=>x>1)){if(w[0]>1)h++;for(let i=Math.max(0,f-2-n);i<=Math.min(e-1,w.length-1);i++)if(w[i]>1)z.push([n,i,w[i]]);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));n++}
if(h||counts[1]===0)console.log({deleted:[p[e],p[f]],endpoint:p[f+1],g,l,r,L,R,n,h,z});
if(!h&&!z.length){counts[1]++;first=[p[e],p[f]];break}
}
console.log(first,counts);
```

Packing and independent full-tape replay:
```js
const X=2000,bad=new Uint8Array(X+1),p=[];for(let q=3;q<=X;q+=2)if(!bad[q]){p.push(q);for(let j=q*q;j<=X;j+=2*q)bad[j]=1;}
function simulate(e,f){
const v=p.filter((_,i)=>i!==e&&i!==f),s=e-1,t=f>=0?f-2:s;
let a=Int16Array.from(v.slice(1),(x,i)=>(x-v[i])/2), n=a.length,b=new Int16Array(n),d=0;
let wall=true,allOverlap=true,last=-1,L=new Set(),R=new Set();
while(n){let hot=false;
 for(let i=0;i<n;i++)if(a[i]>1){hot=true;if(!i)wall=false;if(i<=s&&i+d>=t)allOverlap=false;if(f<0&&i<=s&&i+d>=s){L.add(s-i);R.add(i+d-s);last=d;}}
 if(!hot)break;
 for(let i=0;i+1<n;i++)b[i]=Math.abs(a[i]-a[i+1]);[a,b]=[b,a];n--;d++;
}
return {wall,allOverlap,d,last,L,R};
}
const good=[];let bound=0;
for(let e=1;e<p.length-1;e++){const t=simulate(e,-1);if(t.wall){good.push({e,...t});bound=Math.max(bound,t.last);}}
const z=[Array(good.length).fill(1),Array(good.length).fill(1)],ptr=z.map(a=>a.map(()=>-1));let comparisons=0,extra=0;
for(let i=0;i<good.length;i++)for(let j=0;j<i;j++){
 const e=good[j].e,f=good[i].e,g=f-e-2;if(g<0)continue;
 const ray=!good[j].R.has(g)&&!good[i].L.has(g);
 const overlap=ray||simulate(e,f).allOverlap;
 if(!ray){comparisons++;if(overlap)extra++;}
 for(let k=0;k<2;k++)if((k===0?ray:overlap)&&z[k][i]<z[k][j]+1){z[k][i]=z[k][j]+1;ptr[k][i]=j;}
}
const sol=z.map((a,k)=>{let n=Math.max(...a),i=a.indexOf(n),D=[];while(i>=0){D.push(good[i].e);i=ptr[k][i];}D.reverse();
 const v=p.filter((_,i)=>!D.includes(i));let w=v.slice(1).map((x,i)=>(x-v[i])/2),d=0;while(w.some(x=>x>1)){if(w[0]>1)throw Error('wall');w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));d++;}
 return {n,d,D:D.map(i=>p[i])};});
console.log({p:p.length,bound,comparisons,extra,sol});
```
