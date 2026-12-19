# Exact double overlaps certify 6,881 omissions through 999,983

The finite [exact double-overlap rule](./littlewood-gilbreath-exact-double-overlap-packing-51.md) scales to the million-prime-height tape. On the 78,497 odd primes through 999,983, its longest chain has **6,881 omissions**, versus **5,848** for the [directed-ray filter](./gilbreath-directional-hot-rays-5848-deletion-packing.md) on precisely the same tape. The packed 71,616-prime tape independently keeps the leading half-gap apex binary and reaches a fully binary row at depth **80**. The last five omissions, in order, are 999,307, 999,491, 999,631, 999,763, 999,931.

This maximum is for the exact-double-overlap *certificate*, not for arbitrary safe deletions. There are literal witnesses that do not come with this local certificate. This is not a proof about the unedited infinite tape.

## Streaming the two-parent recurrence

Build the unedited rows once. For each potential omission of prime P[k+1], retain just the single cone around merged gap k through its first fully binary row, plus its two hot-offset sets and its anchored wall result. At original depth 94 the unedited million tape is binary; the last single edit cools at depth 114. Past a single's own cooling depth all later cells are literal XORs, so a Lucas submask sum recovers any requested later boundary cell exactly.

For an adjacent pair of omissions, let x be the first merged slot in the twice-shortened tape and y the second. At depth d the overlap consists of valid start positions j with y−d≤j≤x. Iterate just those cells. A parent that falls through the left end of this start interval avoids the second omission, so read the first single cone at the same index. A parent falling through the right end avoids the first omission, so read the second single cone at its index plus one. At the first contact both reads are standalone. If any child exceeds one, reject the pair; otherwise stop once both standalone tapes have cooled. At that depth every overlap cell has been checked and all cells elsewhere see at most one edit, thus no future cell can get hot.

Use the directed-ray pass as a cheap sufficient certificate. When both tests might improve the dynamic program but the ray test fails, evaluate the literal overlap recurrence. No row past the certified single-edit maximum is needed. The replay visited 1,155,624 such extra pair tests and accepted 48,766 of them. Those are search counts after dominance pruning, not the census of every possible rejected pair.

The longest-chain DP can discard cone arrays once their original indices fall more than 130 behind: each such pair passes automatically, and only the maximum DP entry among far predecessors matters. This is the reason the storage does not grow as the number of omissions times the number of cells in a cone. The correctness of the multiple-deletion join follows by the two-edit base case and the fact that a cell seeing three or more edits has parents each seeing at least two.

## Exact replay

Smaller independent totals: below 2,000 the ray and overlap counts are 38 and 51; below 100,000 they are 855 and 1,042. The literal packed-tape replay at the large cutoff uses all actual half-gap magnitudes, not parity guesses.

```js
function pack(X,maxDepth=128){
const s=new Uint8Array((X>>1)+1),p=[];for(let x=3;x*x<=X;x+=2)if(!s[x>>1])for(let q=x*x;q<=X;q+=2*x)s[q>>1]=1;for(let x=3;x<=X;x+=2)if(!s[x>>1])p.push(x);
const G=Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2),R=[G];let D=0;
while(R[D].some(x=>x>1)&&D<maxDepth){const a=R[D],b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);D++;}
if(R[D].some(x=>x>1))throw Error('original cooling');
const N=G.length-1,bank=[],Lidx=[],far=[-1,-1],len=[[],[]],prev=[[],[]],cut=[-1,-1];let head=0,checks=0,newSeams=0,peakDepth=0,singleBad=[];
function single(k){
 let a=new Uint16Array([G[k]+G[k+1]]),st=k,en=k,L=new Uint8Array(maxDepth+1),Q=L.slice(),rows=[],wall=true;
 for(let d=0;d<=maxDepth;d++){
 rows.push([st,a]);let hot=false;for(let j=0;j<a.length;j++)if(a[j]>1){hot=true;L[k-st-j]=1;Q[d-(k-st-j)]=1;if(!st&&!j)wall=false;}
 if(d>=D&&!hot)return {k,L,Q,rows,wall,dep:d};
 if(d===maxDepth)throw Error('single cap');
 const u=Math.max(0,st-1),v=Math.min(en,N-d-2),b=new Uint16Array(Math.max(0,v-u+1));
 for(let j=u;j<=v;j++){const l=j<st?R[Math.min(d,D)][j]:a[j-st];const r=j+1>en?R[Math.min(d,D)][j+2]:a[j+1-st];b[j-u]=Math.abs(l-r);}
 if(d>=D && (u<st||v>=en)) {
   // Outside the cone is already binary, but its actual bit is still needed.
   for(let j=u;j<=v;j++)if(j<st||j+1>en){const l=j<st?base(d,j):a[j-st];const r=j+1>en?base(d,j+2):a[j+1-st];b[j-u]=Math.abs(l-r);}
 }
 a=b;st=u;en=v;
 }
}
function base(d,j){while(R.length<=d){const a=R.at(-1),b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=a[i]^a[i+1];R.push(b);}return R[d][j];}
function overlap(A,B){
 const x=A.k,y=B.k-1,delta=y-x;
 let a=new Uint16Array(maxDepth+1),b=a.slice(),st=x,en=x-1;
 for(let d=delta;d<=Math.max(A.dep,B.dep);d++){
  const u=Math.max(0,y-d),v=Math.min(x,N-d-2);
  for(let j=u;j<=v;j++){
   let l,r;
   if(j<st||j>en){const [k,g]=A.rows[d-1]??[];l=g?g[j-k]:singleBit(A,d-1,j);}
   else l=a[j-st];
   if(j+1>en){const [k,g]=B.rows[d-1]??[];r=g?g[j+2-k]:singleBit(B,d-1,j+2);}
   else r=a[j+1-st];
   if(l===undefined||r===undefined)throw Error(JSON.stringify({x,y,d,j,st,en,l,r}));
   const z=Math.abs(l-r);if(z>1)return false;
   b[j-u]=z;
  }
  [a,b]=[b,a];st=u;en=v;
 }
 return true;
}
function singleBit(A,d,j){
 const [k,g]=A.rows[A.dep];let z=0;
 for(let x=0;x<=d-A.dep;x++)if((x&(d-A.dep))===x){const t=j+x;z^=t<k?base(A.dep,t):t>=k+g.length?base(A.dep,t+1):g[t-k];}
 return z;
}
for(let k=0;k<G.length-1;k++){
 const S=single(k);peakDepth=Math.max(peakDepth,S.dep);if(!S.wall){singleBad.push(p[k+1]);continue;}const i=Lidx.length;Lidx.push(k);
 while(head<i && k-Lidx[head]>maxDepth+2){for(let d=0;d<2;d++)if(far[d]<0||len[d][head]>len[d][far[d]])far[d]=head;bank[head]=null;head++;}
 const best=far.slice();
 for(let j=i-1;j>=head;j--){
   const A=bank[j],dist=k-A.k-2;if(dist<0)continue;
   const ra=!A.Q[dist]&&!S.L[dist];
   if(ra&&(best[0]<0||len[0][j]>len[0][best[0]]))best[0]=j;
   if(best[1]>=0&&len[1][j]<=len[1][best[1]])continue;
   let pass=ra;if(!ra){checks++;pass=overlap(A,S);if(pass)newSeams++;}
   if(pass)best[1]=j;
 }
 for(let d=0;d<2;d++){prev[d].push(best[d]);len[d].push(1+(best[d]<0?0:len[d][best[d]]));if(cut[d]<0||len[d][i]>len[d][cut[d]])cut[d]=i;}
 bank.push(S);
}
const out=cut.map((c,t)=>{const omitted=new Set();for(let j=c;j>=0;j=prev[t][j])omitted.add(Lidx[j]+1);
 const V=p.filter((_,i)=>!omitted.has(i));let d=0,a=Uint16Array.from(V.slice(1),(x,i)=>(x-V[i])/2);while(a.some(x=>x>1)){if(a[0]>1)throw Error('packed wall failure');const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);a=b;d++;}
 return [omitted.size,d,[...omitted].slice(0,5).map(i=>p[i])];});
return {X,p:p.length,D,peakDepth,checks,newSeams,singleBad,out};}

const audit=pack(1000000);
if(JSON.stringify(audit.out.map(a=>a.slice(0,2)))!=='[[5848,74],[6881,80]]')throw Error(JSON.stringify(audit));
console.log(audit);
```
