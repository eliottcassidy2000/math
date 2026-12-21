# At the ten-gap bottleneck, 475 reads suffice

[The full ten-gap check](https://github.com/eliottcassidy2000/math/blob/f09b6bc6fc4aa30db281cb001ecf146673a3450e/research/shannon-gilbreath-ten-gap-span-sharp-317-fourth-wheel.md) uses a block compiler with maximum width 1,257. At its bottleneck p=14,925,871 the actual ten-gap span is 203. The following exact simplex certificate works with **475** old entries at that prefix, using no future marks except the span. This does not establish a better width for the full million-prefix panel.

Condition first on the same named ten-bit phase and carry it through every sweep. For the input simplex, each branch retains the exact common budget. The interval image under subtraction of two phases and then absolute value is a sound outer bound even when adjacent values are correlated. At the cut check **all** terminal diagonal entries, rather than requiring the current ten lanes to be binary. If d is the old exit diagonal and b the next unread binary old driver, the new diagonal starts with |b−d_0| and each subsequent entry is the absolute difference of the previous new entry and the corresponding old entry. Thus binary d stays binary for every unread binary suffix, by the [universal-cut identity](https://github.com/eliottcassidy2000/math/blob/8b0114214271e1106387a898f2ed0789f6bc6fbf/research/weil-gilbreath-empty-cut-is-universal-binary-suffix.md). The original complete prime scan certifies the old tail binary beyond row 146.

Without branching the fixed-phase interval hull needs 558 reads to make all current lanes binary, or 549 to certify all diagonal exits. Replacing the simplex by its box gives 565 and 556, respectively. Subdividing only where the terminal test fails certifies width 475 with 52,511 branch visits across 563 split phases. At each subdivision the children partition the parity lattice at a chosen coordinate; tightening by the residual common budget does not discard any feasible lift. This is a sufficient width, not a lower bound.

```js

let P0=14925871,K=10,ps=[];
function prime(n){if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>1;}
for(let n=P0-26000;n<=P0+500;n+=2)if(prime(n))ps.push(n);
let j=ps.indexOf(P0),E=[];
for(let i=1;i<=j;i++){let x=(ps[i]-ps[i-1])/2;for(let h=0;h<E.length;h++){let y=E[h];E[h]=x;x=Math.abs(x-y)}E.push(x)}
let S=(ps[j+K]-P0)/2;

const W=E.slice(0,475);
function safe(lo,hi) {
 let a=lo.slice(),z=hi.slice();
 for(let b of W){let l=b,h=b;for(let j=0;j<K;j++){
  let x=a[j],y=z[j],q=(x^l)&1,m=Math.max(0,x-h,l-y);
  a[j]=m+((m^q)&1);z[j]=Math.max(y-l,h-x);l=x;h=y;
 }}
 for(let t=0;t<K;t++){
  if(z[0]>1)return false;
  for(let j=0;j<K-t-1;j++){
   let m=Math.max(0,a[j]-z[j+1],a[j+1]-z[j]),q=(a[j]^a[j+1])&1;
   z[j]=Math.max(z[j]-a[j+1],z[j+1]-a[j]);a[j]=m+((m^q)&1);
  }
 }
 return true;
}
let nodes=0,refine=0;
for(let ph=0;ph<1<<K;ph++){
 let lo=Array.from({length:K},(_,i)=>ph>>i&1?1:2),rem=S-lo.reduce((a,b)=>a+b,0);
 if(rem<0)continue;
 let hi=lo.map(x=>x+2*(rem>>1));
 if(safe(lo,hi))continue;
 refine++;let Q=[[lo,hi]];
 while(Q.length){
  let [a,b]=Q.pop();nodes++;let R=S-a.reduce((s,x)=>s+x,0);
  if(R<0)continue;
  let f=a.map((x,j)=>Math.min(b[j],x+2*(R>>1)));
  if(safe(a,f))continue;
  let sz=0,j=0;
  for(let i=0;i<K;i++)if(f[i]-a[i]>=sz){j=i;sz=f[i]-a[i];}
  if(!sz)throw Error("bad leaf");
  let mid=a[j]+2*(sz>>2),bb=f.slice(),aa=a.slice();bb[j]=mid;aa[j]=mid+2;
  Q.push([aa,f],[a,bb]);
 }
}
if(S!==203||j!==1552||nodes!==52511||refine!==563)throw Error("receipt");
console.log({S,nodes,refine});

```
