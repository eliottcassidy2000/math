# Certifying the row-110 Gilbreath seed with 40,253 raw magnitudes unread

On the first 262,144 odd-prime half-gaps, through 3,681,151, **40,253 raw magnitudes can each be replaced by a two-value parity band**, independently. For all 2^40253 resulting tapes the wall is binary at each normalized row through 110 and the **whole row 110 is identical**, not just its cap. Its odd-index lane is binary and the other lane has cap 2. The [two-bit tail of Heraclitus](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) then certifies a binary row by 128, with parity only on the other lane. No interior exact height is input to the certificate.

## Use actual changed supports, not full dependency cones

Pick the lower allowed value as a canonical baseline at each unread site. A single switch changes some named sites in each successive row relative to that baseline. Require that, in every row before 110, different switches have disjoint changed supports and that no sites from two such supports are adjacent. Require also that every switch has disappeared by row 110 and that it does not cause a hot wall output earlier. These are finite tests on single switches relative to the canonical tape.

Then every subset of switches can be performed together. Induct over rows: any update reads either no changed parent, or parents whose changes are all from the same one of the switches. Its new value is exactly the baseline value or the value from that individual switch. Hence different switches retain their independently replayed supports, no wall output becomes hot, and all completions synchronize at row 110. This is the feature that lets the certificate pack switches whose **full** cones overlap substantially, unlike [the disjoint-cone paired-sum certificate](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md).

A forward greedy discovery pass over the actual sample selected the 40,253 sites. At each chosen site with half-gap ≥3 the choices are the two values of its parity in the four-wide band [3,6], [7,10], and so on; at a chosen half-gap 1 or 2 the menu is respectively {1,3} or {2,4}. All other heights are exact. An independent verification pass resets every chosen site to its **lower** value and checks the single switches again. The largest disappearance depth is 110. Neither knowing which band member is actual, nor using a simultaneous synthetic tape as if it were prime data, is necessary for this verification. The demonstration extracts the coarse observations and marked positions from a sieve; there is no claim that the greedy *discovery* can find the same mask without ever seeing the original gaps, or that the mask is optimal.

The verifier below takes only the lower-endpoint array and the mask, so it can be run on these coarser observations independently of discovery. Its last loop keeps only the specified lane and parity-capped entries at row 110, and certifies the remaining nine double steps. It contrasts [Shannon's whole-cone geometry](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md) with the support of a marked perturbation, and uses the sort of named information separation in [the interval sign test](https://github.com/eliottcassidy2000/math/blob/6a6939325d7e2142f5d1d9a78c3ddf8a79d2f752/research/weil-gilbreath-interval-credit-constrained-endpoint-sign-rank.md). This certifies a finite rooted seed, not its renewal at arbitrary heights.

```js
function propose(N=262144,D=110){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;}
 if(p.length!==N+2) throw Error("sieve");
 const rows=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
 for(let r=1;r<=D;r++){const a=rows.at(-1),b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);rows.push(b);}
 if(rows.some(a=>a[0]>1))throw Error("baseline wall");
 const lane=rows[D].some((x,i)=>!(i&1)&&x>1)?1:0;
 if(rows[D].some((x,i)=>x>((i&1)===lane?1:2)))throw Error("baseline seed");
 const occupied=rows.map(r=>new Uint8Array(r.length)),selected=[], rejected=[0,0],deaths=new Uint32Array(D+2);
 const A=new Uint8Array(D+1),B=new Uint8Array(D+1),changed=[];
 for(let j=0;j<N;j++){
  const g=rows[0][j];
  let v=g<3?g+2:(g-3)%4<2?g+2:g-2;A[0]=v;
  let off=j,w=1,alt=A,tmp=B;changed.length=0;let reason=-1,death=D+1;
  for(let r=0;r<=D;r++){
   const a=rows[r],mark=occupied[r];
   let u=w,v=-1;
   for(let k=0;k<w;k++)if(alt[k]!==a[off+k]){
    const i=off+k;
    if(mark[i]||mark[i-1]||mark[i+1]){reason=0;break;}
    if((i===0&&alt[k]>1)||(r===D&&alt[k]>((i&1)===lane?1:2))){reason=1;break;}
    changed.push([r,i]);u=Math.min(u,k);v=k;
   }
   if(reason>=0)break;
   if(v<0){death=r;break;}
   if(r===D)break;
   const l=Math.max(0,off+u-1),h=Math.min(rows[r+1].length-1,off+v);
   for(let i=l;i<=h;i++){
    const k=i-off,x=k>=0&&k<w?alt[k]:a[i],y=k+1>=0&&k+1<w?alt[k+1]:a[i+1];
    tmp[i-l]=Math.abs(x-y);
   }
   off=l;w=h-l+1;[alt,tmp]=[tmp,alt];
  }
  if(reason>=0){rejected[reason]++;continue;}
  for(const [r,i] of changed)occupied[r][i]=1;
  selected.push(j);deaths[death]++;
 }
 return {N,D,prime:p.at(-1),lane,total:selected.length,rejected,deaths:Array.from(deaths),first:selected.slice(0,20),last:selected.slice(-5),selected};
}

function certify(lo, marked, D=110){
 const N=lo.length,rows=[Uint8Array.from(lo)];
 for(let r=1;r<=D;r++){
  const a=rows.at(-1),b=new Uint8Array(a.length-1);
  for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);rows.push(b);
 }
 if(rows.some(a=>a[0]>1))throw Error("baseline edge");
 const occ=rows.slice(0,-1).map(r=>new Uint8Array(r.length));let maxDeath=0,tot=0;
 for(let j=0;j<N;j++)if(marked[j]){
  let k=j,A=[lo[j]+2],dead=false;tot++;
  for(let r=0;r<=D;r++){
   const a=rows[r];let l=A.length,h=-1;
   for(let q=0;q<A.length;q++)if(A[q]!==a[k+q]){
    const i=k+q;
    if(r===D||occ[r][i]||occ[r][i-1]||occ[r][i+1]||(i===0&&A[q]>1))throw Error([j,r,i]);
    l=Math.min(l,q);h=q;
   }
   if(h<0){maxDeath=Math.max(maxDeath,r);dead=true;break;}for(let q=l;q<=h;q++)if(A[q]!==a[k+q])occ[r][k+q]=1;
   const left=Math.max(0,k+l-1),right=Math.min(rows[r+1].length-1,k+h),B=[];
   const at=i=>i<k||i>=k+A.length?a[i]:A[i-k];
   for(let i=left;i<=right;i++)B.push(Math.abs(at(i)-at(i+1)));A=B;k=left;
  }
  if(!dead)throw Error("still active");
 }
 // Row 110 is exact across all representations. Retain only its gate lane and integer parity/cap.
 const b=rows[D],lane=1;if(b.some((v,i)=>v>((i&1)===lane?1:2)))throw Error("seed");
 let gates=[],caps=[];b.forEach((v,i)=>(i%2?gates:caps).push(i%2?v:2-(v&1)));
 for(let t=0;t<=9;t++){
  if(caps[0]>1)throw Error("even wall");
  if(caps.every(v=>v<=1))return [tot,maxDeath,D+2*t];
  if(caps[0]>1+gates[0])throw Error("odd wall");
  const A=[];for(let i=0;i+1<caps.length;i++){
   const g=gates[i],u=caps[i],v=caps[i+1];
   A.push(Math.max((u^v)&1,u-g-(g^(v&1)),v-g-(g^(u&1))));
  }
  gates=gates.slice(1).map((v,i)=>v^gates[i]);caps=A;
 }
 throw Error("deadline");
}
function rawDemo(N, mask){
 const F=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
 for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let k=p*p;k<F.length;k+=p)F[k]=1;}
 if(P.length!==N+2)throw Error("sieve");
 const X=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
 return [Uint8Array.from(X,(g,i)=>!mask[i]||g<3||(g-3)%4<2?g:g-2),P.at(-1)];
}

const a=propose(),m=new Uint8Array(a.N);for(const i of a.selected)m[i]=1;
const [x,p]=rawDemo(m.length,m);
const v=certify(x,m);
if(p!==3681151||v.join()!=="40253,110,128")throw Error(JSON.stringify([v,p]));
console.log(v,p);
```
