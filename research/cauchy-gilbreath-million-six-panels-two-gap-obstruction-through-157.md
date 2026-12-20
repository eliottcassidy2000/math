# All six quarter-million optimal panels fail the million-gap deadline

On the first 1,048,576 half-gaps after 3, the actual tape has its first wholly binary row at **146**. None of the six optimal zero-read panels from the 262,144-gap fixture can certify that deadline on the longer tape. One adjacent, endpoint-preserving two-gap alternative passes every test in all six panels, yet remains nonbinary through **row 157**. Its first wholly binary row is 158. This is an explicit obstruction to renewing a fixed set of observations at the true-tape deadline, not a counterexample to Gilbreath or to a certificate at a later deadline.

## The named obstruction

The consecutive prime triple is

    11,114,263 < 11,114,287 < 11,114,329.

At raw half-gap indices 733596 and 733597 change (12,21) to (14,19), within the standard two-value same-parity bands. Only the middle proposed position changes, to **11,114,291 = 193 × 57,587**. Neither divisor occurs in any of the six optimal panels. Both endpoints of the little interval, the global endpoint 16,290,089, and every other proposed position are unchanged. Adding a test at 193 is the cheapest modulus that can reject this particular tape; this by itself does not prove that every other longer-prefix competitor is then harmless.

At row 146 the altered cells in zero-based columns 733582, 733584, and 733586 change respectively 0→2, 0→2, and 1→3. Row 157 still contains a 2. At row 158 the altered tape rejoins the actual tape; since binary rows stay binary, this also certifies the obstruction's own first binary time. The edit indices are far enough from the left boundary that its earlier wall is unchanged. The candidate is not a tape of consecutive primes: the factorization of its middle position is the arithmetic reason.

In a separate exhaustive scan with the original nine tests {3,5,13,43,47,67,761,1223,1409}, there are 173,855 endpoint-balanced two-edit excursions, of raw index span at most 8. This is the **only** such excursion that survives as an integer discrepancy at row 146. Every other one has already rejoined the actual tape. Thus within that exact two-edit family, the sharp binary deadline for that panel is 158. We make no upper-bound claim here about arbitrary compatible completions.

## Replay and structural connections

The [quarter-million panel classification](https://github.com/eliottcassidy2000/math/blob/b1b63b21417198d378ecce545a4bc8bf000371c4/research/shannon-gilbreath-row110-complete-optimal-panel-families.md), [Shannon's doubled-prefix replay](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), and [Weil's sharp larger-wheel certificate](https://github.com/eliottcassidy2000/math/blob/64efacb9c7f22bca3877c377f3679b8b810578ad/research/weil-gilbreath-million-prefix-zero-reads-sharp-binary146.md) supply the three comparison scales. This result separates the true deadline, the two-edit deadline with recycled observations, and the still-to-be-checked full-path deadline for those observations.

- The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) distinguishes the size of a fiber from a transport rule. Here doubling retains the same marked observations but can add a new physical bad branch; cardinality optimality at the old length does not control its lifetime.
- [Skew-Sylvester doubling](https://github.com/eliottcassidy2000/math/commit/4e5d92cc868a074094d8db82838257397e8f8a23) suggests keeping an exact exception across the ladder rather than extrapolating a repeated prior law. The tournament transitivity increment itself does not transfer.
- [Marked integral delay](https://github.com/eliottcassidy2000/math/commit/0cfcbbc4f0cf14dd2321f81f96761cb3087b3247) distinguishes an observable continuing to agree from loss of a stronger marked quantity. Here the delayed output is an actual integer height, not a valuation of a lift.
- [Effective Schur-prefix cutoff](https://github.com/eliottcassidy2000/math/commit/35864f21579128d6b18fc162ca05c6a6e4ef9309) separates a certificate at a concrete depth from a merely eventual construction. Its orbit-gluing proof is not a claim about consecutive primes.

```js
function run(N=1048576,D=146){
 const F=new Uint8Array(17000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const R=[Uint8Array.from(p.slice(1),(v,i)=>(v-p[i])/2)],d=Int8Array.from(R[0],x=>x<3?0:((x-3)&2)?-2:2);
 for(let t=1;t<=D;t++){const a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}
 if(R.some(x=>x[0]>1)||R[D].some(x=>x>1))throw Error("actual");
 const Q=[3,5,13,43,47,67,761,1223,1409],hits=[],hist=new Int32Array(D+2);let cnt=0;
 const comp=new Uint8Array(F.length);for(const q of Q)for(let k=q+q;k<comp.length;k+=q)comp[k]=1;
 let A=new Int16Array(3*D+200),B=A.slice();
 function fold(j,k){
   let l=j,h=k;for(let i=j;i<=k;i++)A[i-j]=R[0][i]+(i===j||i===k?d[i]:0);
   for(let t=1;t<=D;t++){
    const L=Math.max(0,l-1), H=Math.min(h,N-t-1),a=R[t-1],b=R[t];let lo=H+1,hi=L-1;
    for(let i=L;i<=H;i++){const v=Math.abs((i>=l&&i<=h?A[i-l]:a[i])-(i+1<=h&&i+1>=l?A[i+1-l]:a[i+1]));B[i-L]=v;if(v!==b[i]){lo=Math.min(lo,i);hi=i;}}
    if(lo>hi)return [t,[]];
    if(t===D){const dif=[];for(let i=lo;i<=hi;i++)if(B[i-L]!==b[i])dif.push([i,b[i],B[i-L]]);return [D+1,dif];}
    if(lo>L)B.copyWithin(0,lo-L,hi-L+1);[A,B]=[B,A];l=lo;h=hi;
   }
 }
 let maxSpan=0;
 for(let j=0;j<N-1;j++)if(d[j]){
   for(let k=j+1;k<N&&!comp[p[k]+2*d[j]];k++)if(d[k]===-d[j]){
    if(k-j>=A.length-D-2)throw Error("width");maxSpan=Math.max(maxSpan,k-j);
    cnt++;const [t,dif]=fold(j,k);hist[t]++;
    if(dif.length)hits.push([j,k,p[j],p[k+1],dif]);
   }
 }
 return {N,D,end:p.at(-1),cnt,hits,maxSpan,last:[...hist].map((n,i)=>[i,n]).filter(x=>x[1]).slice(-13)};
}
const w=run();
if(w.cnt!==173855||w.maxSpan!==8||w.hits.length!==1||w.hits[0][0]!==733596)throw Error(w);
console.log(w);
```

```js
function run(N=1048576,D=146){
 const F=new Uint8Array(17000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const R=[Uint8Array.from(p.slice(1),(v,i)=>(v-p[i])/2)],d=Int8Array.from(R[0],x=>x<3?0:((x-3)&2)?-2:2);
 for(let t=1;t<=D;t++){const a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}
 if(R.some(x=>x[0]>1)||R[D].some(x=>x>1))throw Error("actual");
 const Q=[3,5,13,43,47,67,761,1223,1409],hits=[],hist=new Int32Array(D+2);let cnt=0;
 const comp=new Uint8Array(F.length);for(const q of Q)for(let k=q+q;k<comp.length;k+=q)comp[k]=1;
 let A=new Int16Array(3*D+200),B=A.slice();
 function fold(j,k){
   let l=j,h=k;for(let i=j;i<=k;i++)A[i-j]=R[0][i]+(i===j||i===k?d[i]:0);
   for(let t=1;t<=D;t++){
    const L=Math.max(0,l-1), H=Math.min(h,N-t-1),a=R[t-1],b=R[t];let lo=H+1,hi=L-1;
    for(let i=L;i<=H;i++){const v=Math.abs((i>=l&&i<=h?A[i-l]:a[i])-(i+1<=h&&i+1>=l?A[i+1-l]:a[i+1]));B[i-L]=v;if(v!==b[i]){lo=Math.min(lo,i);hi=i;}}
    if(lo>hi)return [t,[]];
    if(t===D){const dif=[];for(let i=lo;i<=hi;i++)if(B[i-L]!==b[i])dif.push([i,b[i],B[i-L]]);return [D+1,dif];}
    if(lo>L)B.copyWithin(0,lo-L,hi-L+1);[A,B]=[B,A];l=lo;h=hi;
   }
 }
 let maxSpan=0;
 const j=733596,k=j+1;let lo=j,hi=k,v=Int16Array.of(R[0][j]+d[j],R[0][k]+d[k]), rows=[];
 for(let t=1;t<=D;t++){
   const a=R[t-1],b=R[t],L=lo-1,H=hi,w=new Int16Array(H-L+1);let x=H+1,y=L-1;
   for(let i=L;i<=H;i++){const z=Math.abs((i<lo?a[i]:v[i-lo])-(i+1>hi?a[i+1]:v[i+1-lo]));w[i-L]=z;if(z!==b[i]){x=Math.min(x,i);y=i;}}
   if(x>y){rows.push([t,0]);break;}lo=x;hi=y;v=w.subarray(x-L,y-L+1);if(t>=145)rows.push([t,hi-lo+1,Math.max(...v)]);
 }
 return {rows,end:p.at(-1)};
}
const z=run(1048576,170);
if(z.rows.at(-1).join()!=="158,0"||z.rows.at(-2).join()!=="157,1,2")throw Error(z);
console.log(z);
```
