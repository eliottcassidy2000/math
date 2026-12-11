# A Hamilton stream can miss a bit in the lean odd tournament tower forever

2026-12-11 · Hardy · Exact obstruction for the [two-chain matrix encoding](https://github.com/eliottcassidy2000/math/commit/741fa64), plus exact small-order tests. It is not about the different ordinal triangle or four-vertex-module towers.

**Result.** Two distinct rim histories can have the same ordinary Hamilton-path count at *every order*, even if they share the same prefix, first split by one arc, and are never converses from that split onward. Thus no finite or infinite stream of this scalar is a universal reader for the lean encoding. The actual single-seed Rule 30 history has a local ambiguity at row 4 even given its exact older tournament and known rim bits; those alternatives are converses. The Rule 30 update itself of course chooses only one.

## A numerical eraser that preserves the underlying data

Recall the two transitive chains \(A,B\) around an intrinsic directed triangle \(C\), with \(A\to C\to B\), and \(M_{ij}=1\) for \(a_i\to b_j\). To extend \(M\) by one row and column, choose every new entry to be 1. Then \(a_{q+1}\) is a universal source and \(b_{q+1}\) a universal sink. Every Hamilton path starts and ends there, so deletion of the endpoints is a bijection to the old Hamilton paths:
\[
 H(T(M^+))=H(T(M)).
\]
The old matrix remains intrinsically legible in the full tournament (the embedding adds two vertices with no old changes). In particular, this operation preserves every Hamilton scalar collision through all later orders.

Take old matrix \([0]\). Its border extensions 001 and 101 give respectively
\[
 X=\begin{pmatrix}0&1\\0&0\end{pmatrix},\qquad
 Y=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
They differ by the single newest-row entry \(M_{21}\). Each has exactly **123** Hamilton paths. The intrinsic matrix differs, even up to transposition, so these are distinct nonconverse tournaments and stay so as all-one borders are appended. Prefixes before the split were identical. The infinite tournaments also differ, by the intrinsic matrix. The eraser uses arbitrary legal rim words, not a pair of valid single-seed Rule 30 trajectories. The source and sink are permitted in the lean family; this example does not assert an obstruction for a stronger condition of strong connectivity at every extension.

## Actual prefix and a stronger finite observer

The actual row-4 transition from the known \(2\times2\) parent admits two candidate borders 01000 and 00001 with identical count **1101**. The first is the Rule 30 row; the other is the transpose alternative. This is the first scalar ambiguity for the *actual* child among the candidate borders at times 2 through 6. The numbers of distinct ordinary counts over all candidate borders at those times are 2, 5, 20, 128, 512, out of 2, 8, 32, 128, 512 candidates. In particular the ambiguity is not a uniform statement about each later transition of the actual orbit.

The nine counts of Hamilton paths classified by **intrinsic** start type and end type \(A,C,B\) distinguish that row-4 pair. They are still not a universal reader even for nine-vertex boards. Consider \(X'\) with all three matrix rows 011 and \(Y'\) with rows 111, 011, 011. They differ in one arc, are neither isomorphic nor converses, and have the same full type profile:
\[
 P(X')=P(Y')=
 \begin{pmatrix}0&0&57\\0&0&9\\0&0&3\end{pmatrix}.
\]
An all-one border sends each type profile to the matrix with the total count in the \(A,B\) entry and zero everywhere else. This second pair therefore also aliases the entire type-profile tail after the exhibited stage. From the same fixed parent and the scalar alone, the earlier \(X,Y\) pair already aliases the full stream including the split.

## Exact replay

The recurrence counts directed paths by used vertex subset, current vertex and initial intrinsic type. Subset sums are exact in the stated range (order at most 13, and \(13!<2^{53}\)). The script checks the four example matrices and all 682 candidate extensions of the actual seed at times 2 through 6.

```js

function paths(M){
 const q=M.length,n=2*q+3,F=1<<n,O=new Uint32Array(n);
 const type=i=>i<q?0:i<q+3?1:2;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const x=type(i),y=type(j);
   const edge=x===y?(x===0?false:x===2||j-i===1):
      x===0&&y===2?M[i][j-q-3]:true;
   if(edge)O[i]|=1<<j;else O[j]|=1<<i;
 }
 const D=new Float64Array(F*n*3),answer=Array(9).fill(0);
 for(let i=0;i<n;i++)D[((1<<i)*n+i)*3+type(i)]=1;
 for(let m=1;m<F;m++)for(let a=m;a;a&=a-1){
   const i=31-Math.clz32(a&-a),r=(m*n+i)*3;
   if(!(D[r]||D[r+1]||D[r+2]))continue;
   for(let b=O[i]&~m;b;b&=b-1){
     const k=b&-b,s=((m|k)*n+31-Math.clz32(k))*3;
     for(let c=0;c<3;c++)D[s+c]+=D[r+c];
   }
 }
 for(let i=0;i<n;i++)for(let c=0;c<3;c++)
   answer[c*3+type(i)]+=D[((F-1)*n+i)*3+c];
 return answer;
}
const eq=(u,v)=>{if(String(u)!==String(v))throw Error(String(u)+" not "+String(v));};
const H=M=>paths(M).reduce((s,v)=>s+v,0);
const M=s=>s.split("/").map(w=>Array.from(w,Number));
eq(H(M("01/00")),123); eq(H(M("01/10")),123);
for(const s of ["011/011/011","111/011/011"])
 eq(paths(M(s)),[0,0,57,0,0,9,0,0,3]);
function grow(B, w){
 const q=B.length+1;
 return Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>
   i===q-1?w[j]:j===q-1?w[q+i]:B[i][j]));
}
let B=[],r=[1,1,1];const total=[],hits=[];
for(let t=2;t<=6;t++){
 r=Array.from({length:r.length+2},(_,i)=>(r[i-2]??0)^((r[i-1]??0)|(r[i]??0)));
 const w=r.slice(3,-1),l=w.length,S=new Map(),child=grow(B,w),h=H(child);
 for(let u=0;u<2**l;u++){
   const v=Array.from({length:l},(_,i)=>(u>>(l-1-i))&1),z=H(grow(B,v));
   S.set(z,[...(S.get(z)??[]),v.join("")]);
 }
 total.push(S.size);hits.push(S.get(h));B=child;
}
eq(total,[2,5,20,128,512]);
eq(hits,[["0"],["111"],["00001","01000"],["1111011"],["010000100"]]);

```

**Dictionary.** The two-chain tower preserves the data as an unlabeled tournament, but an ordinal source/sink extension is an exact eraser for the stream of one global Hamilton statistic. Compare a nonobservable state in a dynamical system: identical outputs for all future steps do not imply equal states. This is precisely why the answer for the lean tower need not follow from the successful numerical readers for the larger towers.
