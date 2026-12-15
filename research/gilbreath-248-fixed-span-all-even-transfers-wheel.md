# The compensated 248-gap guard with no mod-12 freeze

Extend the [mod-12 two-gap experiment](https://github.com/eliottcassidy2000/math/blob/f89e8b7289660db04fa9700570ac44f892630ee4/research/gilbreath_248_fixed_span_compensated_gap.md) to every positive **even** transfer d, allowing the compensator anywhere on either side *inside the supplied plate*. Keep the plate's total span and every other raw gap fixed. Increase the gap ending at k by d and decrease exactly one gap ending at k+j by d, preserving positivity. Test the identical 143 positive-depth cells and the same in-strip baseline.

**Exact result.** Of 3,386 candidates in the relevant range −234≤j≤180, j≠0, exactly 70 pass the full guard. Their transfer sizes and counts are
```
d       2  4   6  8  10 12 14 16 18 20
passes 27  6  16  3   7  3  2  2  2  2
```
Of those passing words only one evades divisibility by 3, 5 and 7 at all moved labels: the adjacent right transfer (j,d)=(1,6). Its only moved prime label would be 191913037=457·463·907. Thus **none of the tested** even fixed-span two-gap repairs is induced by another actual-prime word with the same untouched labels. In particular a few small-prime tests do survive relaxing the residue freeze, but mod five at k−2 by itself no longer suffices.

For j<0, the labels at k+j through k−1 are shifted by −d. For j>0, those at k through k+j−1 shift by +d. A compensator farther left within the plate cannot change the depth-235 cone ending at k. Its old toll is 252, so the signed rising branch alone excludes d≥10 there (height at least six). **The enumeration below does not extend left of j=−234 for transfers d=2,4,6,8**, since the cone at k can still pass there. Consequently the preceding none-actual assertion is restricted to the tested j-range; a distant left compensator at small d is not classified here. The old mod-12 theorem did not have that issue because its minimum d was 12.

## Replay

```js
const P0=191913031,L=P0-11000,R=P0+9000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]),k=P.indexOf(P0),MIN=-80,MAX=180,lo=k+MIN-172;
if(P[k-1]!==191912783||lo<0||k+MAX>=P.length)throw Error("anchor");
const gaps=P.slice(lo+1,k+MAX+1).map((v,i)=>v-P[lo+i]),slot=k-lo-1;
const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function base(G){let x=gaps.slice();x[slot]=G;for(let j=1;j<172;j++)x=step(x);return x;}
function edge(x){let e=[];for(const v of x){const f=[v];for(const u of e)f.push(Math.abs(f.at(-1)-u));e=f;}return e;}
const g=j=>0<=j&&j<=65?63:96<=j&&j<=97?3:104<=j&&j<=108?4:0;
function guard(x){
 let bad=[],n=0;
 for(let d=0;d<=63;d++,x=step(x))
  for(let j=MIN+1;j<=MAX;j++)
   if(g(j)<=d&&d<=Math.max(g(j),g(j-1))){
    if(d)n++;
    if(x[j-MIN-d]>4)bad.push([j,d,x[j-MIN-d]]);
   }
 if(n!==143)throw Error(n);
 return bad;
}
const band=(x,i,j)=>x.slice(i-MIN,j+1-MIN),sig=x=>edge(band(x,43,68));

const row=Int16Array.from(gaps);
const gg=Array.from({length:64},()=>[]);
for(let d=0;d<64;d++)for(let j=MIN+1;j<=MAX;j++)if(g(j)<=d&&d<=Math.max(g(j),g(j-1)))gg[d].push(j-MIN-d);
const x=new Int16Array(row.length),y=new Int16Array(row.length);
function score(G,j,H) {
 x.set(row);x[slot]=G;x[slot+j]=H;let a=x,b=y,n=a.length,f=0;
 for(let l=1;l<=235;l++){
  if(l>=172)for(const i of gg[l-172])if(a[i]>4)f++;
  if(l<235){for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];}
 }return f;
}
function toll(a){let s=0;while(a.length){s+=a.at(-1);a=step(a);}return s;}
const trim=gaps.slice(slot-234,slot);

const counts={},survivors=[];
let trials=0;
for(let j=-234;j<=180;j++)if(j){
 const H=row[slot+j];
 for(let d=2;d<H;d+=2){
  trials++;
  if(score(248+d,j,H-d))continue;
  counts[d]=(counts[d]??0)+1;
  const moved=(j<0?P.slice(k+j,k):P.slice(k,k+j)).map(p=>p+(j<0?-d:d));
  if(!moved.some(p=>[3,5,7].some(l=>p%l===0))){
   const p=moved.find(p=>mark[p-L]);survivors.push([j,d,p,p/457]);
  }
 }
}
const want={"2":27,"4":6,"6":16,"8":3,"10":7,"12":3,"14":2,"16":2,"18":2,"20":2};
if(trials!==3386||JSON.stringify(counts)!==JSON.stringify(want)||
 JSON.stringify(survivors)!=="[[1,6,191913037,419941]]")throw Error({trials,counts,survivors});
console.log({trials,counts,survivors});

```

This is a finite transfer statement for the given guard, not a bound for more simultaneous raw changes or a proof of Gilbreath.
