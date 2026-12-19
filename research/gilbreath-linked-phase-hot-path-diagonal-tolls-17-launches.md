# A linked hot-path budget keeps all 17 launch phases and the diagonal toll

At the old prime **299,903** and future half-gap cap 64, a single common release depth for the first 17 new edges is **263** (relative to the old depth-8 binary suffix). Keeping the release depth for each phase rather than taking 263 everywhere saves 32–51 further depths for the batch sizes below. This extends [Shannon's exact three-launch phase-conditioned experiment](https://github.com/eliottcassidy2000/math/blob/433706d08e058834dd426305b20b6aa11fb5c70a/research/gilbreath-prime-299903-parity-conditioned-cooling-cutoffs.md) to 17 via a parity-toll relaxation, not via an exact integer census. It does not improve the best total-append certificate, and does not prove anything about actual unbounded prime gaps.

## One phase for the whole path

Use the [ordered hot-path lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/8f507c8d7cc7d253b0c424d2189fbeef81db81e0/abstract-concepts/gilbreath-ordered-hot-path-cooling-265-appends.md) but do not independently minimize any path segment. At depth t in the sideways batch strip, b_j(t) is the cap's actual parity in column j, with b_0=B the old binary suffix. A launch phase is (b_1(0),...,b_w(0)); thereafter the full parity is fixed by b_j(t+1)=b_j(t) XOR b_(j−1)(t). The right-front initial height of parity a is at most 64−a.

If an actual cell is hot (height at least 2), repeatedly follow its larger parent. That parent must itself be hot, so this path never starts on the old binary boundary. Its total sibling toll plus initial parity is at most 62. The exact relaxation that replaces each sibling height by its true parity gives the minimum possible charge C_j(t):
```
C_0(t)=infinity,   C_j(0)=b_j(0),
C_j(t+1)=min(C_j(t)+b_(j−1)(t), C_(j−1)(t)+b_j(t)).
```
The second term pays the **diagonal** sibling rather than zero. Therefore a cell with C_j(t)>62 is cold. If every column is cold at one depth, binary closure keeps it cold through subsequent active rows of the strip and the final staircase.

Compute in a depth-first tree of launch prefixes. Extending a prefix by one bit needs just one new parity row and one charge row. The time is O(H·2^w) for initial horizon H, space O(wH+2^w) if the leaf cutoffs are retained. No justification from this computation says the least relaxed cost is itself attainable by integer heights.

## Replay

The old right edge is binary from depth 8 by the [checkpoint replay](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md). Generate its parity by the Lucas submask sum on the reversed original half-gaps. On each leaf, record one plus the latest survivor of the relaxed charge test in **any** of the 17 columns. Those cutoffs occupy 74 distinct depths from 182 to 263. For another batch of width k, use the [ordinary pulse price](https://github.com/eliottcassidy2000/abstract-structures/blob/037e6ac929bdd4886691364085cb082761c6d950/abstract-concepts/gilbreath-unrestricted-multistage-schedule-248-appends.md). Its incoming pulse stream is the original 17th integrated parity stream of the same leaf, now certified binary. The first passing depths are:
```
k      price      common launch 263      phase-conditioned launch
7       275                   900                         863
15      615                  1627                        1593
31     1487                  3403                        3352
63     3999                  8552                        8512
95     8527                 17747                       17709
127   12095                 25057                       25025
```

```js
const X=299903,W=17,H=360,A=new Uint8Array(X+1);A.fill(1);A[0]=A[1]=0;
for(let p=2;p*p<=X;p++)if(A[p])for(let j=p*p;j<=X;j+=p)A[j]=0;
const P=[];for(let p=3;p<=X;p+=2)if(A[p])P.push(p);
const g=P.slice(1).map((p,i)=>((p-P[i])/2)&1).reverse();
const N=g.length-8,B=new Uint8Array(N);
for(let t=0;t<N;t++){
  const k=t+8;let a=0;
  for(let j=k;;j=(j-1)&k){a^=g[j];if(!j)break;}
  B[t]=a;
}
const py=Array.from({length:W+1},()=>new Uint8Array(H+1)),C=py.map(()=>new Uint8Array(H+1));
const Ls=new Uint16Array(2**W);py[0].set(B.slice(0,H+1));C[0].fill(63);
function dfs(j,code,prev){
 if(j>W){Ls[code]=prev;return;}
 const b=py[j],c=C[j],bp=py[j-1],cp=C[j-1];
 for(let a=0;a<2;a++){
  b[0]=a;c[0]=a;let last=0;
  for(let t=0;t<H;t++){
   b[t+1]=b[t]^bp[t];c[t+1]=Math.min(63,c[t]+bp[t],cp[t]+b[t]);
   if(c[t+1]<=62)last=t+1;
  }
  dfs(j+1,2*code+a,Math.max(prev,last+1));
 }
}
dfs(1,0,0);
const mask=new Int32Array(1<<W),basis=new Int32Array(W);
for(let k=0;k<W;k++)for(let t=0;t<32;t++)if((t&k)===k)basis[k]|=1<<t;
for(let j=1;j<mask.length;j++){
 const bit=j&-j;mask[j]=mask[j-bit]^basis[31-Math.clz32(bit)];
}
let y=B;
for(let j=0;j<W;j++){
 const u=new Uint8Array(y.length+1);for(let t=0;t<y.length;t++)u[t+1]=u[t]^y[t];y=u;
}
const S=new Uint32Array(y.length+32);
for(let t=0;t<y.length;t++)S[t+32]=S[t]+y[t];
const ds=[...new Set(Ls)],DC=Math.max(...ds);
function costs(d,b){
 let base=0;const a=new Int16Array(32);
 for(let r=0;r<32;r++){
  const l=d+((r-d)&31),h=b+((r-b)&31),z=S[h]-S[l];
  base+=z;a[r]=(h-l)/32-2*z;
 }
 return [base,a];
}
function all(b,c,conditioned){
 const C=new Map(ds.map(d=>[d,costs(d,b)])),U=C.get(DC);
 for(let j=0;j<mask.length;j++){
  const t=conditioned?C.get(Ls[j]):U;let w=t[0],h=mask[j]>>>0;
  while(h){const bit=h&-h;w+=t[1][31-Math.clz32(bit)];h=(h^bit)>>>0;}
  if(w<=c)return false;
 }
 return true;
}
const out=[];
for(const k of [7,15,31,63,95,127]){
 const c=62*2**Math.floor(Math.log2(k))+(k-1)*(k+2)/2,row=[k,c];
 for(const cond of [false,true]){
  let l=DC,h=y.length;if(!all(h,c,cond))throw "horizon";
  while(h-l>1){let b=(h+l)>>1;if(all(b,c,cond))h=b;else l=b;}
  row.push(h);
 }
 out.push(row);
}
if(JSON.stringify(out)!==JSON.stringify([[7,275,900,863],[15,615,1627,1593],[31,1487,3403,3352],[63,3999,8552,8512],[95,8527,17747,17709],[127,12095,25057,25025]]))throw out;
```

This combines a cheap many-launch relaxation with a reachable-phase-compatible reserve: a phase's earliest **certified** cold time follows that same phase into the next batch. It remains an upper bound on cooling in the cap-64 hypothetical family.
