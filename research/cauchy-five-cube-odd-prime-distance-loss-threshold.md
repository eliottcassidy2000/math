# Sharp onset of odd-prime distance loss in the literal affine five-cube

For a retained subset of Boolean vertices, take the original integer rows (1,x). Its distance over a prime field is the minimum support of a nonzero affine functional on the retained set, so a smaller odd-prime distance loses a physical-erasure guarantee. The [four-cube classification](https://github.com/eliottcassidy2000/math/blob/118857ced0fa48485d233042deb35eb006123fbc/research/cauchy-punctured-affine-cube-odd-prime-distance-loss.md) distinguishes this from merely failing to span. [Hadamard's pure-rank bound](https://github.com/eliottcassidy2000/math/blob/7195b568dcccd1482391fcaddf0eaa7846a56b23/research/boolean-cube-sharp-odd-only-rank-loss-after-puncturing.md) allows at most eleven retained vertices in five dimensions for outright odd-prime rank loss.

**Distance result:** any retained set of at least **17** five-cube vertices keeps its binary distance at every odd prime. At **16** vertices this can fail even though the full retained bank still spans integrally. One witness, in binary-mask labels starting at zero, is
```
0,3,5,7,9,11,13,14,17,19,21,22,25,26,28,30 .
```
Its distances are 6 over F₂, 5 over F₃, and 6 over F₅. Thus the first puncture-induced loss is at 16 deletions, whereas pure rank loss first occurs at 21.

## Complete finite reduction

Only odd primes 3 and 5 need testing. An affine 6×6 Boolean determinant has absolute value at most 6: scale the last five columns by minus two and add the constant column to each; the sign determinant is at most 6³ by Hadamard's inequality, and the scaling factor is 32. Thus any binary-spanning survivor bank contains an odd determinant of absolute value 1,3, or 5 and survives all larger primes.

For any odd affine form denote its full cube zero set by Z. If a retained set S has an odd-prime distance smaller than its binary distance because of this form, then every binary affine hyperplane has strictly fewer retained points than |Z ∩ S|. Adding omitted elements of Z preserves the strict inequalities: the right side gains one and each left side gains at most one. It also preserves binary rank. Thus to maximize size we may take **all of Z** and add outside vertices, with the uniform capacity |Z|−1 on each of the 62 binary affine hyperplanes. Conversely every nonempty bank satisfying these capacities does have genuine distance loss and spans mod 2.

Forms with at most three active coordinates need not be enumerated. Their zero sets on the smaller active cube are in binary affine hyperplanes: at one or two coordinates this is immediate; at three coordinates an odd-field form has at most three zeros (for each of the two values in one coordinate look at the two distinct targets in the other two, whose multiplicities sum to at most three). Three points lie in a binary affine plane. Thus only four or five active entries matter.

Use coordinate flips to make every active slope 1 in F₃, or 1 or 2 in F₅; then reorder coordinates and run every constant. For each remaining normalized Z use exact capacity branching on its complement. Reject any already overfull hyperplane. Skip a form if 2(|Z|−1) falls below the current lower bound, because complementary binary affine hyperplanes bound the total size by that number. This search keeps all optimal normalized form/extension pairs. Its final maximum is 16. Only F₃ forms with five active slopes contribute at equality; after normalization the two targets are 0 and 2, interchanged by the full flip, each with 168 extensions. This count is for the form/extension ledger, not a count of different banks modulo symmetry.

## Replay

```js
function search(m=5){
 const N=1<<m,points=[...Array(N).keys()],pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const hyper=[];
 for(let a=1;a<N;a++)for(let b=0;b<2;b++)hyper.push(points.filter(x=>(pc(a&x)&1)===b));
 let max=0, witnesses=[],cases=0;
 for(const p of [3,5])for(let r=4;r<=m;r++)for(let t=0;t<=(p===3?0:r);t++)for(let b=0;b<p;b++){
  const Z=points.filter(x=>(pc(x&((1<<r)-1))+pc(x&((1<<t)-1)))%p===b);
  if(!Z.length||2*(Z.length-1)<max)continue;
  const zset=new Set(Z),cap=hyper.map(H=>Z.length-1-H.filter(v=>zset.has(v)).length);
  if(cap.some(x=>x<0))continue;
  const outside=points.filter(x=>!zset.has(x)),ix=outside.map(v=>hyper.map((H,i)=>H.includes(v)?i:-1).filter(i=>i>=0));
  const R=[];cases++;
  function dfs(i){
    if(Z.length+R.length+outside.length-i<max)return;
    if(i===outside.length){
      if(Z.length+R.length>max){max=Z.length+R.length;witnesses=[];}
      if(Z.length+R.length===max)witnesses.push({p,r,t,b,Z,R:R.slice()});
      return;
    }
    if(ix[i].every(j=>cap[j]>0)){ix[i].forEach(j=>cap[j]--);R.push(outside[i]);dfs(i+1);R.pop();ix[i].forEach(j=>cap[j]++);}
    dfs(i+1);
  }dfs(0);
 }
 return {max,cases,witnesses,num:witnesses.length};
}
const R=search();if(R.max!==16||R.witnesses.length!==336)throw Error("onset");
const hist={};
for(const w of R.witnesses){const k=[w.p,w.r,w.t,w.b].join(":");hist[k]=(hist[k]??0)+1;}
console.log({max:R.max,hist,first:R.witnesses[0]});
const W=[0,3,5,7,9,11,13,14,17,19,21,22,25,26,28,30];
function distance(p){
 let d=W.length;
 for(let n=1;n<p**6;n++){const a=Array.from({length:6},(_,i)=>Math.floor(n/p**i)%p);
  d=Math.min(d,W.filter(x=>a.reduce((s,v,i)=>s+v*(i?x>>(i-1)&1:1),0)%p).length);}
 return d;
}
if(JSON.stringify([2,3,5].map(distance))!==JSON.stringify([6,5,6]))throw Error("distance");
```
