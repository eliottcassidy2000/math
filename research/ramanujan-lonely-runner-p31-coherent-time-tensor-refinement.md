# The mod-31 endpoint bank with coherent fastest-runner time grids

For fifteen distinct positive speeds prime to 31, combine the [two-sided mod-31 endpoint bank](https://github.com/eliottcassidy2000/math/blob/228edea978456fa8ed110cb27a801591b018ea14/research/littlewood-lonely-runner-p31-two-sided-endpoint-bank-sharp-failure-37.md) with the 96 [fastest-runner time reads](https://github.com/eliottcassidy2000/math/blob/4671862045b30cedafe9d27a0392c9b4d42636dc/research/ramanujan-lonely-runner-sixteen-three-coordinate-physical-grid.md). Then the first complete failure of the combined bank is at maximum **86**, unique there. It is cleared at time **1/20** with minimum distance **3/20**. Refining the 96 times to all 928 half-step samples between the same fastest-runner endpoints eliminates this example (time **11/688**) and clears all maxima through **220** with this combined bank. No claim of sharpness at 220, or of unrestricted clearance of the prime gate.

## What the tensor preserves, and what makes the recursion stop

Fix maximum M and use the 15 signed classes modulo 31 as variable registers, one speed choice per class. The original a/31 times already clear missing classes. For a physical time t, define B(t,i,x) to be 1 precisely when speed x in class i is a strict blocker. This is a time × class × candidate tensor with a ragged candidate axis. Its contractions are not independent phase choices: a selection x_i evaluates every row at the *same* x_i. In particular the row's blocker count is the sum of B(t,i,x_i); positivity, not parity, is the cover criterion. The endpoint rows with variable time are implications, one for each potential source choice and endpoint sign. All rows are computed from exact modular products, keeping the real interval threshold. At t=d/(qM), the reduced residue of dx modulo qM has distance from 0 strictly less than qM/16 precisely for a blocker.

The projection onto individual domain supports is necessary, not sufficient. A row whose blockers are all in one class forces that class down to those choices; an empty row closes the branch. The recurrence splits the remaining register with shortest domain, assigning one value per child. Children collectively cover the parent assignments and each child strictly decreases the total residual domain size. A purported empty fixed point that omits a child is not a certificate. This is the concrete split between [Kleene's recursion theorem](https://doi.org/10.2307/2267778), which supplies a program index with the desired self-reference for an effective builder, and a well-founded finite replay, which supplies correctness and termination here. Neither supplies a decreasing measure when M itself is unbounded.

The [arithmetic tensor geometry source, modular comparison section](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) separates Euclidean error from a high dyadic error. The exact analogue used here is modest: for an integer blocker count in [0,15], a dyadic modulus at least 16 and real residual strictly below 1/2 preserve the count after rounding and reducing, while modulo 2 alone identifies 0 and 2. This is an elementary decoding statement, not an application of the paper's asymptotic tensor preorder. Compare the [CRT register-rank obstruction](https://github.com/eliottcassidy2000/math/blob/749ba8bca82e33e0cb41830e0e8e7c3c8ae263cd/research/lonely-runner-kleene-crt-tensor-certificate-and-rank-obstruction.md) and [archived endpoint incidence S379](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md). The finite certificate retains named time rows, attached speed-choice columns, and their exact shared cuts, not merely marginal counts.

## Replay

The endpoint propagation is adapted from the pinned two-sided-bank source above. The new clauses are the physical-time rows, computed once per maximum and used in the same recursive domains. The coarse register takes d=16k+1,16k+8,16k+15; the finer one takes d=32k+e, e=2,...,30; both take k=0,...,31. The unique coarse survivor in signed-class order is (32,29,34,4,57,25,86,70,71,72,73,43,13,76,15).

```js
const mod=(x,m)=>(x%m+m)%m,cls=r=>Math.min(r%31,31-r%31)-1;
const inv=[0];for(let r=1;r<31;r++){let a=1;while(a*r%31!==1)a++;inv.push(a);}
const at=function at(M,fine=false) {
 const D=Array.from({length:15},()=>[]);for(let x=1;x<=M;x++)if(x%31)D[cls(x)].push(x);
 const Gd=[];for(let k=0;k<32;k++)for(const e of (fine?Array.from({length:29},(_,i)=>i+2):[1,8,15])){const z=fine?32:16,d=z*k+e,N=z*M;Gd.push(D.map(xs=>xs.reduce((acc,x,j)=>{let t=d*x%N;return acc+(Math.min(t,N-t)<M?1<<j:0)},0)));}
 const F=new Map();for(const d of D)for(const v of d){
  const N=496*v,R=31*v,a=inv[v%31];let G=[[],[]];for(let i=0;i<15;i++){
   let u=0,l=0; if(i!==cls(v))for(let j=0;j<D[i].length;j++){const x=D[i][j],z=16*(a*x%31)*v;const f=mod(z+15*x,N),b=mod(z-47*x,N);
    if(Math.min(f,N-f)<R)u|=1<<j;if(Math.min(b,N-b)<R)l|=1<<j;}
   G[0].push(u);G[1].push(l);
  } F.set(v,G);
 }
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};let nodes=0,total=0,first;
 function go(A){nodes++;
  let changed=true;while(changed){changed=false;
   for(const row of Gd){let who=-1;for(let k=0;k<15;k++)if(row[k]&A[k]){if(who!==-1){who=-2;break;}who=k;}if(who===-1)return;if(who>=0&&(A[who]&row[who])!==A[who]){A[who]&=row[who];changed=true;}}
   for(let i=0;i<15;i++){
    let B=A[i];for(let j=0;j<D[i].length;j++)if(B>>j&1){
      if(F.get(D[i][j]).some(row=>!row.some((x,k)=>x&A[k])))B^=1<<j;
    }
    if(!B)return;if(B!==A[i]){A[i]=B;changed=true;}
    if(pop(B)===1){
      const x=D[i][31-Math.clz32(B)];
      for(const row of F.get(x)){
        let at=-1;for(let k=0;k<15;k++)if(row[k]&A[k]){if(at!==-1){at=-2;break;}at=k;}
        if(at===-1)return;if(at>=0&&(A[at]&row[at])!==A[at]){A[at]&=row[at];changed=true;}
      }
    }
   }
  }
  let pos=-1,best=32;for(let i=0;i<15;i++){const k=pop(A[i]);if(k>1&&k<best){best=k;pos=i;}}
  if(pos<0){total++;first??=A.map((b,i)=>D[i][31-Math.clz32(b)]);return;}
  for(let j=0;j<D[pos].length;j++)if(A[pos]>>j&1){const B=A.slice();B[pos]=1<<j;go(B);}
 }
 const A=D.map(d=>(1<<d.length)-1);const k=cls(M);A[k]=1<<(D[k].length-1);go(A);return {M,nodes,total,first};
};
const want=[32,29,34,4,57,25,86,70,71,72,73,43,13,76,15];
for(let M=15;M<=86;M++)if(M%31){let r=at(M);
 if(M<86?r.total!==0:r.total!==1||r.first.join()!==want.join())throw Error("coarse census");}
for(let M=15;M<=220;M++)if(M%31&&at(M,true).total)throw Error("refined bank");
const min=(a,b)=>Math.min(...want.map(v=>{let r=a*v%b;return Math.min(r,b-r)}));
if(min(1,20)!==3||min(11,688)!==44)throw Error("witness");

```
