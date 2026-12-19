# Rule 30: an exact run-gap weight ledger

Write N for the number of ones of a finite binary word padded by zeros, R for its number of one-runs, and g1 and g2 for the number of interior zero gaps of lengths one and two. Let L count one-runs of length at least two followed by at least two zeros (the last run may be counted). A Rule 30 update gives

    N' = 3R - 2g1,
    R' = R - g2 + L.

The first identity keeps the information that a run count alone loses: stuffing in one-cell gaps changes the next weight by twice their number. The second compares skipped gap-two seams to long-run seams. Both hold for every finite word, with no randomness or seed assumption.

For N', write the output as a xor (b or c). Summing as integers, |a|=N, |b or c|=N+R, and |a and (b or c)|=(N-R)+g1: either ab=11 or abc=101. Substitution gives the first formula. For R', count the four-bit patterns for an output zero followed by a one: precisely 0001, 1010, 1011, 1100. The first occurs at the first run plus every gap of length at least three, the middle two count g1, and the last counts L. Since R=1+g1+g2+(number of interior gaps of length at least three) for a nonzero word, this gives the second formula. The zero word is immediate.

## Moving edge, not stationary center

In left-normalized coordinates a prefix of length W>=2 evolves causally. Truncate its old row to W and pad by zeros. Of its output discard exactly the last two cells, with values a xor b and b, where a,b are the last two input cells. Consequently the actual next-prefix weight is exactly

    N'_{prefix} = 3R - 2g1 - (a xor b) - b.

For a periodic prefix, this can be averaged over any full temporal phase cycle without assuming independent marks or losing the two-unit boundary correction.

I augmented the [six-split phase census](https://github.com/eliottcassidy2000/abstract-structures/blob/03e944e1e2463e13d3816fc8f339f399f6e46786/abstract-concepts/rule30-six-clock-splits-and-periodic-run-obstruction.md) to track N and g1 on the *same* phases. At width 200,000, after the same uniform time 1,026,590, the exact attainable phase counts range from **99,507 to 100,583 ones** (49.7535% to 50.2915%). The period-average densities of the seven branches range from **49.9670625% to 50.00671875%**. This is a fixed-width, moving-prefix result for finite nonzero seeds. It does not establish a spatial limit as the width grows, or the limiting balance of the stationary center from a single impulse.

## Replays (JavaScript)

Exhaustive check of the identities on every width from 2 to 16:

```js

const step=a=>{let y=[];for(let j=0;j<a.length+2;j++)y.push((a[j-2]||0)^((a[j-1]||0)|(a[j]||0)));return y};
const R=a=>a.filter((v,j)=>v&&!a[j-1]).length;
const N=a=>a.reduce((s,x)=>s+x,0);
for(let m=2;m<=16;m++)for(let k=0;k<2**m;k++){
 const a=Array.from({length:m},(_,j)=>(k>>>j)&1), y=step(a);let g1=0,g2=0,L=0;
 for(let j=0;j<m;j++)if(a[j]){
  if(!a[j+1]&&a[j+2])g1++;
  if(!a[j+1]&&!a[j+2]&&a[j+3])g2++;
  if(a[j-1]&&!a[j+1]&&!a[j+2])L++;
 }
 if(N(y)!==3*R(a)-2*g1||R(y)!==R(a)-g2+L||
    N(y.slice(0,m))!==N(y)-((a[m-2]^a[m-1])+a[m-1]))throw Error([m,k]);
}
console.log("131068 finite words verified");
```

Phase enumeration. Each branch record lists id, period, minimum and maximum weight, minimum and maximum g1, and sum of weights over one phase cycle.

```js
function clocks(W,stops) {
let bs=[{a:0,b:1,p:1,tau:0,ph:[{r:1,z:0,o:1,mz:0,mo:1,w:1,g:0}],id:"",at:[]}],out=[],split=[];
for(let i=2;i<=W;i++){
const ns=[];
for(const s of bs){
const {a,b,p}=s,cc=[];const get=(v,t)=>(v>>>(t%p))&1;
let q=p,delay=0;
if(b){let c=0,g=0;for(let t=0;t<2*p;t++){g=get(b,t)?0:g+1;delay=Math.max(delay,g+1);if(t<p)c=get(a,t)^(get(b,t)|c);}cc.push(c);}
else {let par=0;for(let t=0;t<p;t++)par^=get(a,t);if(par){q*=2;cc.push(0);}else {cc.push(0,1);split.push([i,s.id,p]);}}
if(q>32)throw Error("pack");
for(let k=0;k<cc.length;k++){
const h=cc[k];let v=0,c=h,st=[];
for(let t=0;t<q;t++){v|=c<<t;const {r,z,o,mz,mo,w,g}=s.ph[t%p];st.push(c?{r:r+Number(z>0),z:0,o:o+1,mz,mo:Math.max(mo,o+1),w:w+1,g:g+Number(z===1)}:{r,z:z+1,o:0,mz:Math.max(mz,z+1),mo,w,g});c=get(a,t)^(get(b,t)|c);}
if(c!==h)throw Error("cycle");
ns.push({a:q===p?b:b|(b<<p),b:v,p:q,tau:s.tau+delay,ph:st,id:s.id+(cc.length===2?k:"")});
}}
bs=ns;if(stops.includes(i))out.push([i,bs.map(s=>[s.id,s.p,Math.min(...s.ph.map(x=>x.w)),Math.max(...s.ph.map(x=>x.w)),Math.min(...s.ph.map(x=>x.g)),Math.max(...s.ph.map(x=>x.g)),s.ph.reduce((z,x)=>z+x.w,0)])]);
}
return {out,split};
}
console.log(clocks(200000,[53208,100000,200000]));

```
