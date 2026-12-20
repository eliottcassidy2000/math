# Row 110 from coarse raw gaps: 41,770 simultaneous unread height bits

For the first 262,144 actual half-gaps starting at prime 3 and ending at 3,681,151, keep the exact heights at unmarked positions. At each of **41,770 marked positions**, keep only its band {4j+1,…,4j+4} and parity. Thus each mark has exactly two possible values. From these input data and the fixed position mask, one can certify simultaneously, for every one of the 2^41770 independent completions:

* the normalized left wall is at most 1 through row 110;
* the entire row 110 is identical to the lower-reference row (every individual change is zero at that depth), so its odd lane is binary and the even lane is at most 2;
* direct propagation of that exact seed gives a binary row at 112; if we intentionally discard its exact even-lane heights, the cap-and-parity transport still certifies binary by row 128.

Related work: [Lagrange’s 2,340 spaced pair sums](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) gives a different observation model, tying the changes in each pair together. [Littlewood’s spaced raw marks](https://github.com/eliottcassidy2000/math/blob/716d7bbb08a633b485c4b42fd8cb24cfec9e4099/research/littlewood-gilbreath-certify-binary-seed-with-sparse-unread-raw-gaps.md) permit overlap by enumerating each cone. Here no cone enumerations or minimum raw spacing are needed. The fixed-mask verifier starts from the lower allowed value at every marked site and never uses the missing bits. Mask *selection* did use the exact reference panel, and the mask is supplied as auxiliary data. This is an erasure certificate, not a claim of net bit compression or a blind mask for subsequent prefixes.

## A necessary and sufficient local rule

In a child cell let d be the signed difference of the two reference parents. Give source i a signed child shift e_i, subtracting its two parent effects before taking any absolute value. Ignore zero shifts. The identity

```
|d + sum_(i in S) e_i| = |d| + sum_(i in S) (|d+e_i|−|d|)
```

holds for every subset S iff there is at most one nonzero shift, or the interval of signed corner values is entirely nonnegative or entirely nonpositive. The latter interval has endpoints d plus the sum of negative shifts and d plus the sum of positive shifts.

For d=0, triangle equality gives the rule. By symmetry assume d>0. If no singleton is strictly across zero, every singleton slope is positive and the identity can hold for all subsets only if the corner selecting all negative shifts is nonnegative. If one singleton lands strictly below zero, pairing that singleton with any other nonzero shift breaks the identity: for another crossing this follows by subtracting the two singleton changes from the paired change; for a noncrossing shift the slope on the original side is positive, unlike the crossing side, and the paired absolute value cannot match that linear extension except for a zero shift. The one-source exception is exact, irrespective of its branch. We also compared this rule to all 16 Boolean corners in 72,171 signed four-source test cells.

Induct on triangle depth. The single-source perturbations give exact simultaneous additive perturbations at every cell that passes this test. An exact wall or cap test then needs only the reference height plus the sum of the positive single-source output changes, which is the largest possible value. This is why unrelated switches may share children: the accepted bank has 3,668 encounters with already occupied signed child cells. If we forbid all such encounters in the same greedy procedure, only 40,891 marks remain. A separate strict disjoint-parent-neighborhood control found 39,453 with a shifted band convention. The local rule also works for several alternatives per independent source (such as paired sums): use each source's most negative and positive shifts at the child to form the corner interval, or allow a single active source. If a strict crossing can occur with two active sources, the binary proof applied to a pair of their alternatives gives the obstruction.

## Reproducible certificate

The [fixed 41,770-position mask](https://github.com/eliottcassidy2000/math/blob/345d527a0f47705baa1602c4843cf14bb6d23299/research/data/heraclitus-gilbreath-row110-signed-switch-mask.txt) uses standard Base64 alphabet characters, each encoding six successive positions from its least significant bit; strip whitespace. This is not a Base64-encoded byte string. Zero-based selected-index checksum (multiply-xor loop below) is 2513077766. The code can either construct the mask from an exact reference panel or verify the supplied mask on a lower-representative vector. In verification mode no prime generation is performed by `bank`; the coarse observation vector alone is enough.

```js
function bank(N,D,mode=1,bucket=1,raw=null,mask=null){
 let P=[]; if(!raw){const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;}}
 const R=[raw??Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2)];
 if(R[0].some(x=>x===0))throw Error("gap overflow");
 for(let t=1;t<=D;t++)R.push(Uint8Array.from({length:N-t},(_,i)=>Math.abs(R[t-1][i+1]-R[t-1][i])));
 if(R.some((r,t)=>r[0]>1||(t===D&&r.some((x,i)=>x>(i%2?1:2)))))throw Error("bad baseline");
 const W=256,K=D+1,F=new Uint8Array((D+1)*W), L=new Int16Array((D+1)*W), U=new Uint16Array((D+1)*W);
 const pos=new Int32Array(K*(K+1)/2),bits=new Uint8Array(pos.length),loss=new Int16Array(pos.length),up=new Uint16Array(pos.length);
 const T=new Int16Array(K), B=new Int16Array(K), indices=[];let shared=0, over=0, conflict=0, active=0;
 for(let j=0;j<N;j++){
   for(let t=0;t<=D;t++){const r=t*W+(j%W);F[r]=L[r]=U[r]=0;}
   if((mask&&!mask[j])||R[0][j]<bucket||j===0)continue;
   const g=R[0][j],base=bucket+4*Math.floor((g-bucket)/4)+((g-bucket)&1);
   const change=base===g?2:-2;
   T.fill(0);B.fill(0);T[0]=change;let old=T,now=B,Z=0,ok=true,inter=0,maxd=0;
   for(let t=1;t<=D&&ok;t++){
     let nonzero=false; const r=R[t-1];
     for(let k=0;k<=t;k++){
       const i=j-k;
       if(i<0||i>=N-t){now[k]=0;continue;}
       const dx=(k<t?old[k]:0)-(k?old[k-1]:0);
       if(!dx){now[k]=0;continue;}
       const d=r[i]-r[i+1], u=t*W+(i%W), f=F[u],h=Math.abs(d+dx)-Math.abs(d), a=d<0?-dx:dx;
       let b=a>0?1:2, l=0;
       if(f)inter++;
       if(!mode&&f){ok=false;conflict++;break;}
       if(d===0){if(f&&!(f&b)){ok=false;conflict++;break;}}
       else if(a< -Math.abs(d)){if(f){ok=false;conflict++;break;}b=4;}
       else if((f&4)||(a<0&&L[u]+a < -Math.abs(d))){ok=false;conflict++;break;}
       else if(a<0)l=a;
       if(t===D&&h){ok=false;over++;break;}
       if((i===0||t===D)&&R[t][i]+U[u]+Math.max(0,h)>(i===0||i%2?1:2)){ok=false;over++;break;}
       now[k]=h;if(h)nonzero=true;pos[Z]=u;bits[Z]=b;loss[Z]=l;up[Z++]=Math.max(0,h);
     }
     [old,now]=[now,old];maxd=t;
     if(!nonzero)break;
   }
   if(mask&&!ok)throw Error('coarse mask failed at '+j);
   if(ok){indices.push(j);shared+=inter;active=Math.max(active,maxd);
     for(let z=0;z<Z;z++){const u=pos[z];F[u]|=bits[z];L[u]+=loss[z];U[u]+=up[z];}}
 }
 return {N,D,last:P.at(-1),mode,bucket,unread:indices.length,shared,over,conflict,active,indices,seed:R[D]};
}

function finish(seed,depth){
 let E=[],A=[];for(let i=0;i<seed.length;i++){
  if(i&1){if(seed[i]>1)throw Error("gate");E.push(seed[i]);}
  else {if(seed[i]>2)throw Error("cap");A.push(2-(seed[i]&1));}
 }
 for(let t=0;;t++){
   if(A[0]>1 || A[0]>1+E[0])throw Error("late wall");
   if(A.every(x=>x<=1))return depth+2*t;
   A=A.slice(1).map((q,i)=>{const g=E[i],p=A[i];return Math.max((p^q)&1,p-g-(g^(q&1)),q-g-(g^(p&1)));});
   E=E.slice(1).map((v,i)=>v^E[i]);
 }
}

const alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
function decodeMask(text,n){
 const s=text.replace(/\s/g,"");if(s.length!==Math.ceil(n/6)||[...s].some(c=>!alphabet.includes(c)))throw Error("mask encoding");
 return Uint8Array.from({length:n},(_,i)=>(alphabet.indexOf(s[Math.floor(i/6)])>>(i%6))&1);
}
function verify(maskText,lower){
 const mask=decodeMask(maskText,lower.length);
 const v=bank(262144,110,1,1,lower,mask);
 const h=v.indices.reduce((h,i)=>Math.imul(h^i,16777619)>>>0,2166136261);
 if(v.unread!==41770||h!==2513077766||v.shared!==3668||finish(v.seed,110)!==128)throw Error("certificate");
 const one=v.seed.slice(1).map((x,i)=>Math.abs(x-v.seed[i]));
 const two=one.slice(1).map((x,i)=>Math.abs(x-one[i]));
 if(one.every(x=>x<=1)||!two.every(x=>x<=1))throw Error('exact binary depth');
 return v.unread;
}
// A reproducible fixture generator, separate from verification:
function fixture(){
 const n=262144,s=new Uint8Array(Math.ceil(2*n*Math.log(2*n))),p=[];
 for(let i=2;i<s.length&&p.length<n+2;i++)if(!s[i]){p.push(i);for(let k=i*i;k<s.length;k+=i)s[k]=1;}
 if(p.at(-1)!==3681151)throw Error("endpoint");
 const actual=Uint8Array.from({length:n},(_,i)=>(p[i+2]-p[i+1])/2),mask=new Uint8Array(n);
 for(const i of bank(n,110,1,1,actual).indices)mask[i]=1;
 // A verifier receives just lower and the mask. At each mark allow lower+2.
 return actual.map((g,i)=>g-(mask[i]&&((g-1)&2)?2:0));
}
// With the linked file's contents in maskText, call verify(maskText,fixture()).
```

The final two-bit transport is the [backward-quota certificate](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) evaluated on the lower reference. All completions have the same parity rows and thus the same binary gate and initial parity caps. Once the leading normalized wall remains 0 or 1, the original prime-2 wall remains 1 by |1−2x|=1. The certificate covers this finite prefix, not the indefinite production of shallow seeds.
