# Odd averaging preserves the minimum degree of nearest radial repairs

[Euclid](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c823412194e99f609a1d5ce72a92c2c8c9da8d06/research/euclid-project11-radial-majority-degree-threshold-f32.md), [Gauss](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8dedcecf680e11f9630dcfd2a2e726f7188c80f2/research/gauss-project11-radial-nearest-repair-boolean-degree.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/0f58cc7389135099ba721c0719dd6e09f898bfe7/research/hadamard-radial-nearest-repair-exact-boolean-degree.md) independently obtained the Boolean degree 5/6 thresholds with Frobenius. **Removing Frobenius does not lower these thresholds, on any palette at any odd binary degree.** It dramatically increases the number of nearest repairs.

## Averaging a nearest repair

Let B=F_2² act by translations on K², with odd m=[K:F_2]. Fix a pinned Frobenius-invariant radial palette P. Write a both-translations correction as R(x)=Tr(x)+h([x]), with coordinatewise absolute trace splitting the marked B, quotient [x]∈V=K²/B, and h(0)=0. This describes all pinned translation repairs. For each quotient square z, the possible nearest correction values A_z are the tied modes of the four labels P(x)+Tr(x), for x in that square. A_z has size 1, 2 or 4, so it is an affine subset of F_2². Frobenius F induces a linear map on V and A_(Fz)=A_z.

If h is any degree-≤d nearest correction, average by the odd sum

    Πh(z) = Σ_(i=0)^(m−1) h(F^i z).

Each summand is in A_z. An odd sum of points in an affine F_2-subspace stays in the subspace. The result is still pinned and nearest, has degree ≤d, and is Frobenius invariant. It equals h when h was already invariant. Thus the averaging map is an affine projection of the nearest degree-≤d space onto its invariant part. All its fibers have the same size for a given palette and cap.

This argument is specifically about **nearest** repairs. For a larger allowed cost, the joint set of acceptable choices need not be affine, so averaging does not justify equivalence of approximate frontiers.

## Top two degrees: a parity and moment calculation

Put n=dim_F2 V=2m−2. The degree-n coefficient is Σ_z h(z); the n degree-(n−1) coefficients, when that sum vanishes, read Σ_z ℓ(z)h(z) on a basis of linear functions ℓ. Hence degree ≤n−2 is equivalent to vanishing of the total and the first moment in each output bit. Under Frobenius these first moments are automatic: they are invariant linear functionals on V*, and V has no nonzero Frobenius-fixed vectors. Indeed Fx−x∈B implies Fx−x=0 by summing over the odd clock, then x∈B.

For invariant corrections the total is the xor of the chosen labels on their orbits (odd orbit sizes); if the affine sum of the mode sets contains zero, the fraction surviving to degree n−2 is 2^(−r), with r the dimension of the sum of their direction spaces. Otherwise none survives. In particular one four-way tied orbit gives exactly one quarter, and degree n−1 adds nothing.

Without the clock, if the four-way tied squares affinely span V, their free two-bit choices alone give surjectivity onto all 2(n+1) total and first-moment bits. Then the fractions surviving to degree n−1 and n−2 are exactly 1/4 and 2^(−2(n+1)), respectively. The replay below finds affine rank 9 for those squares in **every** F_32 palette (computed directly on the all-distinct squares). Thus the corresponding fractions are 1/4 and 1/262144.

## F32 degree census

Counts below are ordered (palette, nearest repair) pairs, not distinct outputs. In the 500-edit stratum:

| Degree cap | Frobenius required | Frobenius not required |
| ---: | ---: | ---: |
| 4 | 0 | 0 |
| 5 | 10,752 | 109000082102157312 |
| 6 | 397,934,592 | 2043483391831205215889717672804352 |
| 7 | 397,934,592 | 133921727567049865028548537404906012672 |
| 8 | 1,591,738,368 | 535686910268199460114194149619624050688 |

At degree 5, precisely 198 of the 360 palettes have nearest repairs, with or without the clock by the projection. Counts on the 510-edit stratum also follow from the replay.

## Exact replay

At each square write its allowed set as an affine baseline plus zero, one or two local free bits. The subset xor transform expresses every high ANF coefficient as an affine equation in these bits. Elimination counts all solutions. The invariant check uses the same high ANF equations with one color variable per orbit and verifies a witness against the direct point sum.

```js
const run=function(){
 const q=32,M=256,mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&32)a^=37;}return r;};
 const sq=x=>mul(x,x),tr=x=>{let r=0,y=x;for(let i=0;i<5;i++){r^=y;y=sq(y);}if(r>1)throw Error("trace");return r;};
 const inv=Array.from({length:q},(_,a)=>{for(let b=1;b<q;b++)if(mul(a,b)===1)return b;return 0;});
 const Q=z=>(sq((z&15)<<1)>>1)|((sq((z>>4)<<1)>>1)<<4);
 let key=new Int16Array(M);key.fill(-2);key[0]=-1;let n=0,cuts=[];
 for(let z=1;z<M;z++)if(key[z]===-2){cuts.push(z);let x=z;do{key[x]=n;x=Q(x);}while(x!==z);n++;}
 const mk=i=>i<0?0n:1n<<BigInt(i), parity=x=>{let a=0;while(x){a^=1;x&=x-1n;}return a;};
 let ANF=Array.from(key,i=>mk(i));for(let j=0;j<8;j++)for(let z=0;z<M;z++)if(z>>j&1)ANF[z]^=ANF[z^(1<<j)];
 let id=new Int8Array(q);id.fill(-1);let m=0;
 for(let j=2;j<q;j++)if(id[j]<0){let a=j;do{id[a]=m;a=sq(a);}while(a!==j);m++;}
 const P=Array.from({length:M},(_,z)=>{const a=(z&15)<<1,b=(z>>4)<<1;
  let entries=[];for(let d=0;d<4;d++){let x=a^(d&1),y=b^(d>>1),o;
  if(!x){o=y?8:6;}else{let s=mul(y,inv[x]);o=s===0?7:s===1?9:id[s];}
  entries.push(o);}return [entries,tr(a)+2*tr(b)];});
 const pop=z=>{let s=0;while(z){s++;z&=z-1;}return s;};
 const bit=n=>1n<<BigInt(n), rhs=bit(2*n),SHIFT=BigInt(n);
 function sys(d,allowed){
  let B=Array(2*n).fill(0n),rank=0;
  const put=(x,t)=>{let row=x^(t?rhs:0n);for(let i=2*n-1;i>=0;i--)if(row&bit(i)){if(B[i])row^=B[i];else{B[i]=row;rank++;return true;}}return row===0n;};
  for(let z=1;z<M;z++)if(pop(z)>d){if(!put(ANF[z],0)||!put(ANF[z]<<SHIFT,0))throw Error("homogeneous");}
  for(let j=0;j<n;j++){
   let A=allowed[j];if(A.length===1){let v=A[0];if(!put(bit(j),v&1)||!put(bit(n+j),v>>1))return null;}
   else if(A.length===2){let u=A[0]^A[1],l=(u===1?2:u===2?1:3),x=(l&1?bit(j):0n)^(l&2?bit(n+j):0n);
   if(!put(x,pop(l&A[0])&1))return null;}
   else if(A.length!==4)throw Error("bad max");
  }
  let x=0n;for(let i=0;i<2*n;i++)if(B[i]&&parity(B[i]&(x|rhs)))x|=bit(i);
  return [2*n-rank,String(x)];
 }
 let out={},examples={},known={},outNon={};
 for(let s=0;s<4096;s++){
  let c=[],par=0;for(let i=0;i<m;i++){let j=s>>(2*i)&3;c.push(j);par^=1<<j;}if(par!==15)continue;
  let A=[],Afull=[],score=0;
  for(let z=0;z<M;z++){const [v,b]=P[z];let C=[0,0,0,0];for(let d=0;d<4;d++){let o=v[d],l=o<6?c[o]:o-6;C[l^b^d]++;}
   let w=Math.max(...C),L=[];score+=w;
   for(let l=0;l<4;l++)if(C[l]===w)L.push(l);
   Afull.push(L);
   if(z===0){if(L.length!==1||L[0])throw Error("pin");}
   else if(cuts[key[z]]===z)A[key[z]]=L;
   else if(String(A[key[z]])!==String(L))throw Error("clock");}
  let FB=Array(9).fill(0),fr=0;for(let z=0;z<M;z++)if(Afull[z].length===4){let x=z|256;for(let i=8;i>=0&&x;i--)if(x>>i&1){if(FB[i])x^=FB[i];else{FB[i]=x;fr++;break;}}}if(fr!==9)throw Error('full-free affine rank');
 let N=0,ax=[],ay=[];
 for(let z=0;z<M;z++){
   let L=Afull[z],v=L[0];ax[z]=[0n,v&1];ay[z]=[0n,v>>1];
   let parts=L.length===2?[L[0]^L[1]]:L.length===4?[1,2]:[];
   for(let d of parts){let u=bit(N++);if(d&1)ax[z][0]^=u;if(d&2)ay[z][0]^=u;}
 }
 for(const b of [ax,ay])for(let i=0;i<8;i++)for(let z=0;z<M;z++)if(z>>i&1){
   b[z][0]^=b[z^(1<<i)][0];b[z][1]^=b[z^(1<<i)][1];
 }
 let free=[],B=Array(N).fill(0n),rk=0,ok=true;
 for(let d=8;d>=4;d--){
   free[d]=ok?N-rk:null;
   for(const b of [ax,ay])for(let z=0;z<M;z++)if(ok&&pop(z)===d){
     let row=b[z][0],t=b[z][1],rhs=bit(N);if(t)row|=rhs;
     for(let i=N-1;i>=0;i--)if(row&bit(i)){if(B[i])row^=B[i];else{B[i]=row;rk++;row=0n;break;}}
     if(row)ok=false;
   }
 }
 let key0=[1024-score,free.slice(4)].join(";"),k0=outNon[key0]??0;outNon[key0]=k0+1;

  let G=[];for(let d=0;d<=8;d++){let s=sys(d,A);G.push(s?s[0]:null);if(s){let y=BigInt(s[1]),H=0;for(let z=0;z<M;z++){let [v,b]=P[z],j=key[z],k=j<0?0:Number(Boolean(y&bit(j)))+2*Number(Boolean(y&bit(n+j)));for(let d=0;d<4;d++){let o=v[d],l=o<6?c[o]:o-6;if(l===(d^b^k))H++;}}if(H!==score)throw Error("score certificate");}}
  let t=G.indexOf(G.find(x=>x!==null)),label=[1024-score,t,G.slice(t)].join(";");
  out[label]=(out[label]??0)+1;examples[label]??=c;let k=1024-score;known[k]??=Array(9).fill(0);G.forEach((x,i)=>{if(x!==null)known[k][i]++;});
 }
 return {n,m,out,examples,known,outNon};
};
const r=run();
const a=Array(9).fill(0n),b=Array(5).fill(0n);
for(const [tag,n] of Object.entries(r.out)){
 const [cost,t,x]=tag.split(";");
 if(cost==="500")x.split(",").forEach((s,i)=>a[Number(t)+i]+=BigInt(n)*(1n<<BigInt(s)));
}
for(const [tag,n] of Object.entries(r.outNon)){
 const [cost,x]=tag.split(";");
 if(cost==="500")x.split(",").forEach((s,i)=>{if(s!=="")b[i]+=BigInt(n)*(1n<<BigInt(s));});
}
if(a.slice(4).join()!=="0,10752,397934592,397934592,1591738368"||
 b.join()!=="0,109000082102157312,2043483391831205215889717672804352,133921727567049865028548537404906012672,535686910268199460114194149619624050688")
 throw Error("degree counts");
```

The [orbit enumerator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e8d36e3bbc1a9fa5616ea42f63ad931d295725d/research/fermat-project11-radial-repair-enumerator.md) accounts for arbitrary nearest choices; the [F8 support obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baad9416b859452c9f925f9ae31b8816c24b435c/research/weil-project11-tame-f8-weighted-minimizers-and-single-probe.md) distinguishes possible single fibers from a compatible partition; and [two-stage radial repair](https://github.com/eliottcassidy2000/math/blob/32d4e929b0a8a5249d2022b41ee2794e34ebbc76/research/project11-radial-two-stage-repair-budget-frontier.md) keeps clock orbits as indivisible constraint weights. Here the affine majority sets are what make symmetry free for existence but expensive for counts. No integral or shtuka descent claim follows.

## Typical clockless palettes

[Shannon's typical-window proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bff20f2d8231b28331bc84ece30910eac4dcb32e/research/shannon-project11-typical-nearest-repair-degree-window.md) also proves an exact clockless fraction, since its final union bound already ranges over **all** degree-≤s scalar tests, not just invariant ones. Put n=2(m−1) and K_s=Σ_(j≤s) binom(n,j). With probability tending to one under the uniform admissible palette, exactly 2^(−2K_s) of the nearest repairs **without** Frobenius have Boolean degree ≤n−s−1, simultaneously up to s=floor(ρm) when 2H₂(ρ/2)+ρ<1.

Indeed a nonzero low-degree test has support at least 2^(n−s); remove the O(mq) unclean squares and take a disjoint-projective-orbit subcollection of size Ω(q 2^(−s)/m). Independently on this collection the probability of four distinct labels is 3/32 per square. The union bound over the 2^K_s tests, followed by the constant-probability parity conditioning, therefore gives injective evaluation on the all-distinct points for **all** tests. Orthogonality to the degree-≤s monomials is equivalent to cutoff n−s−1 in the Boolean cube. Free two-bit choices on the all-distinct squares give those 2K_s independent moment constraints. This explains the corresponding clock-compatible fraction with K_s replaced by the invariant dimension: the clock changes the number of independent readings, not whether a low-degree nearest repair can exist on a specified palette.
