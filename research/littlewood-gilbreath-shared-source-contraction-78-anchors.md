# Shared-source contraction: 83 gap reads or 78 prime anchors

On the 8,192-gap Gilbreath panel from prime 3 to 84,053, with the measured mod-8 colors and common half-gap cap 36, one can certify all 8,191 later wall cells with **83 exact source half-gaps**, or with **78 additional exact prime anchors** starting at the given prime 3. Each count is the minimum within its respective read model for the contracted observer defined here. The anchor-only count allows a cap-certified final suffix. Neither number claims optimality across all certificate designs. Both improve the previous 222 and 160 with no new interior colors. The observed colors still come from the true fold; the arithmetic conjecture is not proved.

Start from [the oriented observer and shared-source obstruction](https://github.com/eliottcassidy2000/math/blob/ca82b5f898593ac488909fac44bfdb803019b091/research/littlewood-gilbreath-oriented-sibling-source-read-minimum.md). For triples a,b,d under a two-level cell, write the first two gates in ordered left-minus-right coordinates. If both signs are forced by their colors and the signs agree, then the two signed differences subtract to plus or minus (a−d). The top gate is **exactly |a−d|**: the shared b cancels rather than receiving two separate values. Equivalently, the two signs attached to b in the expanded expression are opposite. This criterion needs only the colors at the raw triple and its two children.

At every eligible two-level cell, replace its two immediate inputs by the two outer grandparents, and apply the same orientation test to their difference using the top cell's color. Leave the original edges at every other cell. This is one fixed directed acyclic observer with both length-one and length-two edges. On either type the quotient toll on a surviving orientation is the signed color carry plus a possible extra one if the subtracted position is a positive source of color zero. The forward recurrence is still an exact max of upper-quotient minus toll *for this observer*. Therefore the reverse min propagation gives exact source allowances, just as before; a length-two edge simply writes its allowance two rows back. A source must be read iff its ordinary capped quotient is above that allowance, and all 83 mandated reads pass their allowances.

For the anchor alternative, insert these new allowances into [Hardy's hereditary block test](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md). Subtract the positive canonical representatives from a block's exact half-gap sum. In quotient units the excess must be at most every allowance (expressed above the positive representative) at a site whose source cap alone fails. If every such inequality holds the block is certified. This condition persists on subintervals, so repeatedly taking the longest feasible block maximizes the covered prefix at every anchor budget. It takes 78 blocks to cover all sites needing a bound, and the last block stops after 4,094 half-gaps. The rest is cap-certified.

## Exact replay

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&true){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&f===bb)||(er===aa&&fr===bb))){
   send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }
 const base=a.map(x=>(x&mask)||M), Q=a.map((x,i)=>(x-base[i])/M), allow=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));
 const last=need.lastIndexOf(1);
 let left=0,anchors=0;
 while(left<=last){
  let E=0,B=30000,right=left;
  for(let j=left;j<K;j++){E+=Q[j];if(need[j])B=Math.min(B,allow[j]);if(E>B)break;right=j+1;}
  if(right===left)throw Error("singleton");
  left=right;anchors++;
 }
 stats.push({parity,M,mandatory,fail,skipn,anchors,left});
}
if(stats[0].mandatory!==83||stats[0].fail!==0||stats[0].anchors!==78||stats[0].left!==4094)throw Error("unexpected replay");
console.log(stats);
~~~
