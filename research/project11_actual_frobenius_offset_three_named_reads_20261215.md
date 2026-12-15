# Three named phase reads detect the actual mod-25 Frobenius offset

**FINITE-EXACT in the actual Project 11 fourth-defect quotient.** The [lifted cycle computation](https://github.com/eliottcassidy2000/math/blob/6d91da63c74008f0dd3d5ebc12a878b939b1e59f/research/project11_actual_mixed_quotient_frobenius_cycle_obstruction.md) shows why no mixed quotient closes five phases. A finer certificate answers what has to be read: **three phases, one scalar from each, are sufficient and necessary to witness the affine inconsistency.** Even reading every equation at two phases cannot detect it.

Write the starting mixed residue type as (d,e), with separation t=e−d nonzero in F5. Label phase j by the *absolute* phase a=d+j mod 5. In each of the 20 initial charts, pull the five phase membership planes back to the same initial digit x in F5^5, using the genuine lifted Frobenius, not substitution by Y+1 modulo 25. The five affine three-planes then have these properties:

1. Every two intersect, and their two-dimensional normal spaces share the same one-dimensional normal, with the **same offset**.
2. The five normal spaces together have rank three. Cut by the common affine equation and quotient by the common invisible two-space. The remaining objects are five affine lines in a plane, with distinct directions.
3. Of the ten phase triples, precisely two are compatible. Put c=2t+1 modulo 5. They are {c−1,c,c+1} and {c−2,c,c+2}. The other eight are minimal incompatibilities. No four phases meet.

In the quotient plane this says two triple intersections sit on the phase-c line, and their other incident lines split into the ±1 and ±2 pairs. That is the information a rank tally or a successful two-phase comparison loses.

## Exact scalar witness and repair price

For any incompatible triple, the three residual line normals in the quotient plane have a unique relation up to scale, with all three coefficients nonzero. Lift the relation to the original digit space; any remaining common-normal term can be subtracted at one phase using its known common equation. The three resulting forms add to zero while their offsets do not. Thus one scalar per phase suffices. Two cannot suffice because each full pair of planes intersects. A simultaneous change of digit origin adds a common linear evaluation to each offset and cancels in this circuit, so the nonzero sum cannot be caused by a mere reframe.

For initial (d,e)=(2,3) the *first three* phases are compatible; use relative phases 0,1,3 (absolute 2,3,0) instead. After pullback the concrete forms and required offsets are:
```
phase 0: (0,0,1,0,0) · x = 4
phase 1: (0,3,3,4,0) · x = 3
phase 3: (0,2,1,1,0) · x = 1
```
The left sides sum to zero and the right sides sum to 3 modulo 5. In each phase's own digit coordinates, the corresponding named forms have coefficients (0,0,1,0,0), (0,3,2,4,0), (0,2,4,1,1), respectively. The displayed constants belong to the pulled-back form, including the affine Frobenius shift.

If directions and the common equation must stay fixed, exactly **two** phase offsets must be changed to make the five planes meet. No four meet, so one cannot suffice. Keep either original compatible triple and shift the other two quotient lines through its concurrence point. These are the only minimal offset repairs, up to choices along the invisible common kernel. This contrast is useful with the [F4 one-label closure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1db149d3814dec6f8d21ac1947a70d7ada42247a/sources/fermat-f4-nonsplit-bank-one-mark-frobenius-repair.md): adding a label to a new bank is not moving an old affine constraint. Neither finite operation identifies a common Lean pivot or constructs an absolute descent.

## Four fixed reads tolerate one lost phase

Choose a two-dimensional complement W to the common normal in the three-dimensional total normal space. Each phase normal plane meets W in a unique direction. Read one scalar in that direction at each of the four noncentral phases. On the common affine hyperplane, these four scalar equations give the same quotient lines as before. Any three of these four phases are incompatible because both compatible triples contain c. Consequently one erased reply still leaves a contradiction. Three reads cannot tolerate one lost reply, since any two full planes meet. Moreover, for a bank on four distinct phases to have this property it must omit c: any three of the four noncentral phases contain one of the two opposite pairs, so including c would leave a genuinely compatible triple after an erasure. The argument permits a different fixed bank for each known separation, not an unnamed-span assertion.

## Exact fixed distance for any number of lost or wrong replies

Let n_i count queries at each of the five phases. A query specifies one scalar linear consequence of that phase's membership plane, and repeated queries are allowed. The reference replies are the affine offsets, and a competing honest transcript is given by evaluating the same forms on one common x. Require Hamming distance at least D from the reference to every competing transcript.

The exact minimum fixed length is **2D + (D mod 2)**. Let a and b be the two opposite pairs about the center, so each of {center}∪a and {center}∪b is a genuinely compatible triple. A point satisfying such a triple can disagree only at the opposite pair. Therefore the total number of reads on *each* opposite pair must be at least D, regardless of which covectors are read within a phase. If D is odd and there are just 2D reads, the center is unqueried, each pair has load exactly D, and in each pair one phase has load at most floor(D/2). The other two noncentral phases meet, giving a point that can disagree only on those two light phases: at most D−1 reads. This rules out 2D when D is odd.

For the upper bound use only the four noncentral phases with the transverse covectors above. Any competing point fits at most two of their four affine equations, because every three are incompatible. For D=2m read each phase m times. For D=2m+1, read one phase m times and the other three m+1 times. Every two phase loads sum to at least D. Thus the formula includes 3 clean reads, 4 for one marked erasure, and 7 for two marked erasures or for one error per hypothesis. In general substitute D=2E+S+1 for E erroneous replies per hypothesis and S marked erasures. This is a fixed, repeated-query result; it is not a theorem about adaptive policies, distinct covectors, or source-selected Lean probes.

## Replay

Append the block below to the [pinned actual mod-25 defect generator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs). The replay uses finite linear algebra over F5 on the generated points: for each nonempty phase subset compare the coefficient and augmented ranks, verify the common normal and its value in every pair, and confirm the three explicit native and pulled-back covectors. This computes the positions of both compatible triples, not merely their count.

```js
{
let S=V(1,1),x=V(1);for(let i=0;i<5;i++)x=mul(x,S);S=add(S,add(x,scale(add(S,V(1),25),-1,25),25),25);
function inv(e){let i=V(1),v=e;for(let n=3123;n;n>>=1,v=mul(v,v,5))if(n&1)i=mul(i,v,5);i=mul(i,add(V(2),scale(mul(e,i),-1)));if(!eq(mul(e,i),V(1)))throw Error("inverse");return i;}
const U=[...new Map(entries.map(a=>[a.e.join(),{d:a.b%5,v:a.e,i:inv(a.e)}])).values()];
const B=new Map();for(const a of U)for(const b of U)if(a.d!==b.d){let z=mul(a.v,b.i); B.set(z.join(),[a.d,b.d]);}
const ds=[0,1,2,3,4],D=Array.from({length:3125},(_,n)=>ds.map(i=>Math.floor(n/5**i)%5)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),5);
function rank(A){A=A.map(x=>x.slice());let r=0;for(let c=0;c<A[0].length&&r<A.length;c++){let j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let b=ds.find(x=>mod(x*A[r][c],5)===1);A[r]=A[r].map(x=>mod(x*b,5)); for(let k=r+1;k<A.length;k++){let v=A[k][c];A[k]=A[k].map((x,i)=>mod(x-v*A[r][i],5));}r++;}return r;}
const banks=Array.from({length:5},()=>Array.from({length:5},()=>[]));
for(const [k,[d,e]] of B)banks[d][e].push(k.split(",").map(Number));
const Table=[];
for(let t=1;t<5;t++)for(let d=0;d<5;d++){
 const e=mod(d+t,5),u=banks[d][e][0].map(x=>x%5),basis=ds.map(i=>V(...ds.map(j=>+(i===j))));
 let z=u,b=basis;
 const phases=[];
 for(let k=0;k<5;k++){
   const L=banks[(d+k)%5][(e+k)%5],c=L[0];
   const W=L.map(v=>v.map((x,i)=>mod((x-c[i])/5,5)));
   const norm=D.filter(y=>y.some(Boolean)&&W.every(v=>dot(v,y)===0));
   const offset=c.map((x,i)=>mod((x-z[i])/5,5));
   const rows=norm.map(n=>[...b.map(v=>dot(n,v)),dot(n,offset),n]);
   phases.push(rows);
   z=ev(z,S,25);b=b.map(v=>ev(v,S,5));
 }
 const independent=[],miss=[],pairs=[];
 for(let mask=1;mask<32;mask++){
   const P=phases.flatMap((r,j)=>(mask>>j&1)?r.map(v=>v.slice(0,6)):[]);
   const rr=rank(P.map(v=>v.slice(0,5))),a=rank(P);
   if(a===rr)independent.push(mask);else miss.push(mask);
 }
 const minMiss=miss.filter(m=>!miss.some(n=>m!==n&&(m&n)===n));
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
   const h=phases[i].filter(x=>phases[j].some(y=>eq(x.slice(0,5),y.slice(0,5))));
   const g=h.find(v=>v.slice(0,5).find(Boolean)===1);const h2=phases[j].find(v=>eq(v.slice(0,5),g.slice(0,5)));
   pairs.push([i,j,g.slice(0,5),g[5],h2[5],g[6],h2[6]]);
 }
 Table.push({d,t,phases,minMiss,pairs,independent});
}

const weight=m=>m.toString(2).replaceAll("0","").length;
const absolute=(mask,d)=>ds.filter(k=>(mask>>k)&1).map(k=>mod(d+k,5)).sort((a,b)=>a-b).join("");
const centre=t=>mod(2*t+1,5);
for(const {d,t,phases,minMiss,pairs,independent} of Table){
 const c=centre(t), want=[1,2].map(k=>[mod(c-k,5),c,mod(c+k,5)].sort((a,b)=>a-b).join("")).sort();
 const got=independent.filter(m=>weight(m)===3).map(m=>absolute(m,d)).sort();
 if(String(got)!==String(want)||minMiss.length!==8||minMiss.some(m=>weight(m)!==3))throw Error("phase circuits");
 if(pairs.some(x=>!eq(x[2],pairs[0][2])||x[3]!==x[4]||x[3]!==pairs[0][3]))throw Error("shared affine hyperplane");
 const full=phases.flatMap(P=>P.map(x=>x.slice(0,5)));
 if(rank(full)!==3)throw Error("not a two-dimensional visible quotient");
 for(const m of independent.filter(m=>weight(m)===3)){
  const r=phases.flatMap((P,j)=>m>>j&1?P.map(x=>x.slice(0,6)):[]);
  if(rank(r)!==3)throw Error("three-phase fibre");
 }
}
const X=Table.find(z=>z.d===2&&z.t===1);
const certificate=[
 [0,[0,0,1,0,0],[0,0,1,0,0],4],
 [1,[0,3,2,4,0],[0,3,3,4,0],3],
 [3,[0,2,4,1,1],[0,2,1,1,0],1]
];
if(!certificate.every(([j,n,v,c])=>X.phases[j].some(r=>eq(r[6],n)&&eq(r.slice(0,5),v)&&r[5]===c)))throw Error("named rows");
if(!certificate[0][2].every((_,k)=>mod(certificate.reduce((u,r)=>u+r[2][k],0),5)===0)||mod(4+3+1,5)!==3)throw Error("certificate");
console.log("20 charts: two compatible triples, eight minimal inconsistent triples; checked three named phase reads");
}
```
