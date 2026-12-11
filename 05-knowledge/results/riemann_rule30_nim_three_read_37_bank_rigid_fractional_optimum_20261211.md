# Three-read Rule 30–Nim: a 37-row bank and a rigid fractional optimum

At cyclic width eight, use one independent uniform initial row per distinct nonzero Nim weight. Read the sums at times 0,1,2, with no refresh and unchanged weights. Extending the [45-killer orbit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796975342597199) and the [42-row explicit bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796975353819829), the minimum size is between 9 and 37. The fractional minimum is exactly 17/3, attained **only** by the constant 1/45 vector. If the bank must survive every 43-row deletion, it needs exactly 254 rows; for 42 deletions it needs exactly 250.

## Walsh rows, their fractional solution, and rigidity

For masks (a,b,c), form the length-256 integer Walsh transform in x of the sign \((-1)^{b\cdot R(x)+c\cdot R^2(x)}\). For weight w, evaluate the coefficient after applying \(L_w\), the transpose of multiplication by w, to all three masks. Independent rows multiply coefficients, so to be uniform the selected bank must intersect the killer set of every nontrivial mask. The old-only masks vanish for every w. The remaining modes are common-scalar translates of the 65,536 representatives (a,b,1) and the 256 representatives (a,1,0); the verifier checks every translate. It uses the [same cyclic rule and field tower](https://github.com/eliottcassidy2000/math/commit/e65beec3b929c4dd54594d2780e7b70aadc70b73).

The smallest killer set K has 45 elements. The translates of K from (154,115,1) make up a 255-row square submatrix of the cover. Summing its constraints counts every variable 45 times, giving the lower bound 255/45. It is attained by charging 1/45 to each weight. Equality forces each constraint of that submatrix tight.

Index by powers of the primitive Nim element 18 and write \(F(X)=\sum_{18^i\in K}X^i\). For divisors \(1,3,5,15,17,51,85,255\) of 255, the constant coefficients of the remainders modulo the corresponding cyclotomic polynomials are respectively \(45,4,5,3,2,4,1,-4\). None vanishes, so each irreducible cyclotomic polynomial misses F, and the translate submatrix is invertible over Q (reversing exponents does not affect this test). The constant fractional solution is unique. In fact the relaxation requiring at least j killers in every row, with variables in [0,1], has the unique constant solution j/45 and value 255j/45 for every integer 1≤j≤45. By the [finite-template transfer](https://github.com/eliottcassidy2000/math/commit/3f1737006c37ecbdc70530cdccd366ceac9bc8cc), the ordinary fractional value also gives the limit for the corresponding normalized divisor-cover bill.

For 43-deletion protection one needs at least 44 selected killers in every row. The minimum intersection of K with a distinct translate is 3, so any two omitted weights occur together in a translate of K. This makes 44 killers impossible if two weights are omitted; omitting just one always works. This is about the shortest protected **chosen bank**, not the 44-deletion tolerance of the full 255-weight bank.

For 42-deletion protection, omitted weights may not have a triple inside a translate of K. In log coordinates, record all pairs (b−t,c−t) mod 255 with b,c,t in log K. A triple is forbidden exactly when its two differences from its first element belong to that table. Normalize one omission to 0; an exhaustive extension search with that table shows the largest allowed hole set has size five. The witness in Nim weights is {1,18,55,96,233}. Checking the 45-, 46- and 47-killer rows suffices to certify this particular five-hole witness for the whole Walsh system: every larger row has at least 43 killers left regardless. Thus 250 is exact.

## Integer certificates

The lower bound needs only the K orbit. Selecting w covers the shifts in \(wK^{-1}\); inversion turns this into the equivalent translation-cover problem with sets \(w^{-1}K\). Normalize a chosen translate to K. At each node, the top k marginal cover counts give an upper bound for coverage with k further sets. A set with gain below the current deficit minus the top k−1 gains cannot occur. Branch on an uncovered point with fewest eligible sets; order branches by gain and exclude previously tried siblings so each feasible cover is considered. There is no solution of size 6, 7 or 8 (1, 1,493 and 55,223 search nodes with the code below). Size ≤5 is excluded by volume. The exhibited 37-row bank was found by greedy covering of batches of missed Walsh modes; its verification below uses every scalar translate, not just the batches or pairwise marginals.

## Exact replay (JavaScript)

```js
const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}

const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

const R=Array.from({length:N},(_,x)=>step(x)), V=R.map(x=>R[x]);
const W=new Int16Array(N**3);
for(let c=0;c<N;c++)for(let b=0;b<N;b++){
 const k=(c*N+b)*N;
 for(let x=0;x<N;x++)W[k+x]=p[(b&R[x])^(c&V[x])]?-1:1;
 for(let d=1;d<N;d*=2)for(let j=0;j<N;j+=2*d)for(let i=j;i<j+d;i++){
  const a=W[k+i],z=W[k+i+d];W[k+i]=a+z;W[k+i+d]=a-z;
 }
}
const T=Array.from({length:N},(_,w)=>{
 const B=Array.from({length:8},(_,i)=>mul(w,1<<i));
 return Uint8Array.from({length:N},(_,a)=>B.reduce((s,b,i)=>s|(p[a&b]<<i),0));
});
const bank=[7,8,19,22,25,35,39,58,59,63,67,69,73,74,83,85,105,111,116,118,133,134,137,139,151,154,159,173,179,183,186,193,198,202,204,208,212];
const powers=[];for(let x=1;!powers.includes(x);x=mul(x,18))powers.push(x);
if(powers.length!==255)throw Error("primitive element");
const index=new Map(powers.map((w,i)=>[w,i]));
const inds=bank.map(w=>index.get(w));
const holeIndices=[1,18,233,96,55].map(w=>index.get(w));
let crit=null, modes=0, min=255;const killers=new Uint8Array(510);
for(let c=0;c<=1;c++)for(let b=(c?0:1);b<(c?N:2);b++)for(let a=0;a<N;a++){
 modes++;let size=0;
 for(let i=0;i<255;i++){const t=T[powers[i]];const k=+(W[(t[c]*N+t[b])*N+t[a]]===0);
 killers[i]=killers[i+255]=k;size+=k;}
 if(size<min){min=size;crit=powers.filter((_,i)=>killers[i]);}
 if(size<=47)for(let s=0;s<255;s++)if(size-holeIndices.filter(i=>killers[i+s]).length<43)throw Error("holes");
 if(size<45)throw Error("minimum");
 for(let s=0;s<255;s++)if(!inds.some(i=>killers[i+s]))throw Error("bank");
}
if(min!==45||modes!==65792||String(crit.map(w=>index.get(w)))!=="7,13,28,30,31,41,48,50,56,57,63,75,76,96,97,102,112,117,118,119,122,124,127,145,153,155,160,161,168,170,173,175,177,178,184,188,189,197,202,211,223,228,231,232,240")
 throw Error("critical orbit");
const logs=crit.map(w=>index.get(w)), forbidden=Array.from({length:255},()=>new Uint8Array(255));
for(const t of logs)for(const b of logs)for(const c of logs)
 forbidden[(b-t+255)%255][(c-t+255)%255]=1;
let hmax=0, hnodes=0;
function extend(a,b){
 hnodes++;hmax=Math.max(hmax,a.length);
 for(let i=0;i<b.length&&a.length+b.length-i>hmax;i++){
  const x=b[i], rem=b.slice(i+1).filter(y=>a.every(t=>!forbidden[(x-t+255)%255][(y-t+255)%255]));
  extend(a.concat(x),rem);
 }
}
extend([0],Array.from({length:254},(_,i)=>i+1));
if(hmax!==5||hnodes!==10239)throw Error("maximum holes");
const kset=new Set(crit);
const inter=powers.slice(1).map(g=>crit.filter(w=>kset.has(mul(w,g))).length);
if(Math.min(...inter)!==3)throw Error("intersection");
const divisors=[1,3,5,15,17,51,85,255], phi={};
const division=(p,q)=>{const a=p.slice(),k=[];for(let i=a.length-1;i>=q.length-1;i--){
 const z=a[i];k[i-q.length+1]=z;for(let j=0;j<q.length;j++)a[i-q.length+1+j]-=z*q[j];
}return [k,a.slice(0,q.length-1)];};
const f=powers.map(w=>+kset.has(w));
const remainders=[];
for(const d of divisors){let p=Array(d+1).fill(0);p[0]=-1;p[d]=1;
 for(const e of divisors)if(e<d&&d%e===0)p=division(p,phi[e])[0];
 phi[d]=p;remainders.push(division(f,p)[1][0]);}
if(String(remainders)!=="45,4,5,3,2,4,1,-4")throw Error("cyclotomic");
const C=Array.from({length:N},(_,w)=>{const a=new Uint32Array(8);for(const x of crit){const j=mul(w,x);a[j>>5]|=1<<(j&31);}return a;});
const inv=Array.from({length:N},(_,t)=>Array.from({length:255},(_,i)=>i+1).filter(w=>(C[w][t>>5]>>>(t&31))&1));
const pc=(x)=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const rest=new Uint32Array(8).fill(0xffffffff);rest[0]--;for(let j=0;j<8;j++)rest[j]&=~C[1][j];
const used=new Uint8Array(N);used[1]=1;let nodes=0;
const search=(left,k,total,path)=>{
 nodes++;if(!total)return path;if(!k)return null;
 const top=new Int32Array(k), gain=new Uint8Array(N);let max=0;
 for(let w=1;w<N;w++)if(!used[w]){
  let g=0;for(let j=0;j<8;j++)g+=pc(left[j]&C[w][j]);gain[w]=g;
  if(g<=top[k-1])continue;let i=k-1;while(i>0&&g>top[i-1]){top[i]=top[i-1];i--;}top[i]=g;
 }
 if(top.reduce((a,b)=>a+b,0)<total)return null;
 const min=Math.max(1,total-(top.reduce((a,b)=>a+b,0)-top[k-1]));
 let candidates=null;
 for(let t=1;t<N;t++)if((left[t>>5]>>>(t&31))&1){
  const opts=inv[t].filter(w=>!used[w]&&gain[w]>=min);
  if(!candidates||opts.length<candidates.length)candidates=opts;
  if(!opts.length)return null;
 }
 candidates.sort((a,b)=>gain[b]-gain[a]);const done=[];
 for(const w of candidates){used[w]=1;done.push(w);const n=left.map((u,j)=>u&~C[w][j]);const v=search(n,k-1,total-gain[w],path.concat(w));if(v)return v;}
 for(const w of done)used[w]=0;return null;
};
for(let k=6;k<=8;k++){nodes=0;const v=search(rest,k-1,210,[1]);text({k,nodes,v});if(v)throw Error('short cover');}

```
