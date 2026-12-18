# A seven-singleton plus triangle certificate for the unique Rule 30 repair

[Euler's twenty named comparisons](https://github.com/eliottcassidy2000/math/blob/f2576372ae8c9a748ebef42d32c48550b0bcd58a/research/rule30-43-mixed-bank-unique-repair.md) certify that offset 11107 is the only repair of the named 42-read puncture. The question here is **how many of those comparisons are actually needed to certify the repair offset**, not how many tape reads decode an unknown phase.

The twenty comparisons induce exactly ten distinct tests on the 65536 candidate repair classes. Each has two equivalent physical phase pairs after reducing unordered pairs and allowing simultaneous half-period translation. In Euler’s zero-based row numbering, take representatives
```
0,2,3,6,8,10,12,13,15,18.
```
The inclusion-minimal sets of tests that competitors fail are the seven singletons {0},{3},{8},{10},{13},{15},{18}, and the three edges of the triangle on {2,6,12}. In particular:
- **Nine** noiseless tests are necessary and sufficient. Include the seven singletons and any two vertices of the triangle. Feedback does not lower this worst-case number: along the all-pass path the surviving candidates have to reduce to the one target.
- With **one flagged erasure**, **17 distinct physical comparisons** are necessary and sufficient from this witness pool. Query both copies of each singleton and one copy of every triangle vertex.
- With **one arbitrary wrong reply**, this pool cannot certify the repair without rereads. If repeated independently faulty reports on a predicate are allowed, the exact fixed budget is **26**.
- More generally let d=2t+e+1 be the required Hamming distance from the repair's all-pass readout with t wrong replies and e erasures. With repeats permitted the exact fixed requirement in this predicate family is **7d+ceil(3d/2)**.

Indeed, let w_i count repeated reports: each singleton forces w_i≥d, and the triangle forces its three pair sums to be at least d. The three equalities/inequalities give total weight ≥ceil(3d/2), attained by weights floor(d/2),ceil(d/2),ceil(d/2) (for even d use all d/2). Every other failure set contains one of the inclusively minimal ones. This is classification of “valid repair versus not,” not decoding which wrong offset it was.

There is also an exact average-case result. For a uniform random proposed class and truthful reports, the best policy stops at the first failed test or once only 11107 remains. Its optimal expected number is **87092/65536 ≈ 1.328919**. One optimal zero-based order is 6,10,18,0,3,8,13,2,15; its successive survivor counts are 65536,16339,3957,943,232,63,15,5,2,1. On an all-pass prefix I, the next question costs the number still alive, and a fail can stop immediately. A subset dynamic program therefore gives the exact average optimum without assuming independence of the tests.

## Replay

~~~js
const C=[[38940,104477],[38941,104476],[23770,89307],[62682,128219],[23771,89306],[62683,128218],[30040,95577],[30041,95576],[29069,94606],[29070,94605],[35218,100755],[35219,100754],[30160,40495],[45577,73480],[40495,30160],[29382,106202],[40666,94918],[7944,111113],[63452,128989],[63453,128988]];
const N=1<<17,H=N/2,W=new Uint8Array(N);
let x=1n;for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
const A=C.map(([a,b])=>Uint8Array.from({length:H},(_,s)=>W[(a+s)&(N-1)]^W[(b+s)&(N-1)]));
const reps=[], groups=[];
for(let i=0;i<A.length;i++){
 const k=reps.findIndex(j=>A[j].every((v,t)=>v===A[i][t]));
 if(k<0){reps.push(i);groups.push([i]);}else groups[k].push(i);
}
if(reps.join(",")!=="0,2,3,6,8,10,12,13,15,18")throw Error("predicates");
for(const G of groups){
 const p=new Set();
 for(const j of G)for(const t of [0,H]){
  const [a,b]=C[j].map(v=>(v+t)&(N-1));p.add(Math.min(a,b)+","+Math.max(a,b));
 }
 if(p.size!==2)throw Error("physical pairs");
}
const U=new Uint32Array(1<<reps.length),F=U.length-1;let sole=null;
for(let s=0;s<H;s++){
 let m=0;for(let j=0;j<reps.length;j++)if(!A[reps[j]][s])m|=1<<j;
 U[m]++;if(m===0)sole=s;
}
if(U[0]!==1||sole!==11107)throw Error("repair");
const B=[];
for(let i=1;i<=F;i++)if(U[i]){
 let m=(i-1)&i;while(m&&!U[m])m=(m-1)&i;
 if(!m)B.push(i);
}
if(B.join(",")!=="1,4,10,16,32,66,72,128,256,512")throw Error("minimal failure sets");
for(let j=0;j<reps.length;j++)for(let m=0;m<=F;m++)if((m>>j)&1)U[m]+=U[m^(1<<j)];
const dp=new Float64Array(F+1);dp.fill(Infinity);
for(let m=F;m>=0;m--){
 const live=U[F^m];if(live===1){dp[m]=0;continue;}
 for(let j=0;j<reps.length;j++)if(!((m>>j)&1))dp[m]=Math.min(dp[m],live+dp[m|1<<j]);
}
if(dp[0]!==87092)throw Error("expected cost");
~~~

[The Lonely Runner endpoint tensor](https://github.com/eliottcassidy2000/math/commit/3ae6f4a8303777d90882337a54754ae3a591cfdc) fixes named reads before compressing an obstruction; [the K4 tetrahedral XOR atlas](https://github.com/eliottcassidy2000/math/commit/da83de86e962f97ab6ccbdca8b77cff15b1ec7e4) separates a four-vertex switching carrier from its three free comparisons, while here the three tests form a genuine triangle cover, not a parity identity; [joint Mondrian mod-four fault budgets](https://github.com/eliottcassidy2000/math/commit/5837cbd70ecf281e27a4910784762c5f8ca8f616) also certify a fixed target against all rivals rather than recovering every rival. These are the exact structural parallels, not numerical equalities.
