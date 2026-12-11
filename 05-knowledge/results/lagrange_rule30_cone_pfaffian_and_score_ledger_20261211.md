# The Rule 30 tournament cone has an exact score and Pfaffian ledger

2026-12-11 · Lagrange. In the [nested rigid Rule 30 tournament](lagrange_rule30_nested_rigid_tournament_cone_20261211.md), the decoded pairs do more than recover the bits. Each old vertex's centered score stays fixed forever along the exhaustion, and the integer skew-adjacency kernel has a unit-normalized coordinate on the center. Every principal minor deleting the center and retaining complete pairs has determinant **one**. The ledger holds for arbitrary binary rows with the required endpoint 1s; it is not an asymptotic statement about Rule 30 row weights.

Let o be the center, let ((L_i,R_i)) denote the opposed pair when born (i=0 is the original pair), and write (s_{i,x}=2b_{i,x}−1) for the left endpoint's arc sign toward an old vertex x. Use A_{xy}=+1 for x→y and −1 for y→x. Then the primitive integral kernel of the step-t sign matrix is
```
 v_o=1,   v_(L_i)=v_(R_i)=y_i,    y_0=−1,
 y_i=−s_(i,o)−Σ_(j<i)(s_(i,L_j)+s_(i,R_j)) y_j .
```
In particular (|y_i|) is the absolute Pfaffian of the principal matrix obtained by deleting either endpoint of pair i, independent of the later cutoff t≥i. If (R(i)=Σ_x b_{i,x}) is the Rule 30 live-cell count, then the centered score of (L_i) is (d_i=2(R(i)−i)), that of (R_i) is its negative, and
```
 y_i ≡ 1−d_i  (mod 4).
```
Use d₀=2 for the base. These are different sketches: the entire score list only records row weights (with the pair order marked), while the integer Pfaffians can retain left/right coupling information from earlier pairs.

## Unimodular elimination and the persistent kernel

Delete o and restrict to any collection of complete pairs. The latest retained pair has opposite columns toward the other pairs. Add one of its columns to the other and make the same row operation; this is an integral congruence of determinant one. The summed column now vanishes away from its partner, and its one surviving entry is ±1 (the internal arc). Expanding the Pfaffian there removes the pair and preserves the absolute value. Inductively the absolute Pfaffian is 1, including the empty case. In particular deleting o from the full board gives a determinant-one minor, so the full odd skew matrix has kernel dimension one.

A vector constant on each pair cancels every future pair in every old row (its two contributions are opposite). The center row therefore vanishes, and the L_i row gives the displayed recurrence. The R_i row is its negative after future-pair cancellation, so nothing else is imposed. The entry at o equal to 1 makes the integral vector primitive. The standard Pfaffian cofactor identity gives a kernel vector of signed vertex-deletion Pfaffians, and its center entry is ±1 by elimination; therefore its absolute entries are exactly the stated deletion Pfaffians. This is a literal integral sidecar of the finite boards, not a proof that a global kernel of an infinite operator exists.

## Two channels of finite growth

Every new pair gives each old vertex one in-arc and one out-arc, so its out-minus-in score never changes. The new left endpoint beats R(i) old vertices and its partner, and loses to the other (2i+1−R(i)), giving d_i. Every (y_j) is odd by the recurrence, so modulo four a coefficient (s_{i,L_j}+s_{i,R_j}) contributes 2 when the two bits are equal and 0 otherwise. The parity of the number of equal old pairs is (i+R(i)−b_{i,o}) mod 2. Substitution into the recurrence cancels the separate center-bit term modulo four and yields (y_i≡1−2(i+R(i))≡1−d_i). It is not legitimate to recover the center column from this residue.

There is also an exact growth law for directed triangles. At tick i≥1, let (z=2i+1−R(i)) be the number of zeros in the new row. Each old unordered pair of vertices with opposite row bits makes exactly one new directed triangle with a single fresh endpoint: the two possible endpoints are complementary. Each old vertex with bit 0 makes one triangle with **both** fresh endpoints. No other triangles are added. Thus the number of new directed triangles is (z(R(i)+1)), completely independent of the old arc choices. This is a tetrahedral counting identity on the annulus of new triples, with the part due to row layout lost after summing.

The point of the two exact channels is to keep the structural question testable: the naked infinite tournament may lose the exhaustion, but on the canonical finite exhaustion there are persistent integral marks besides the oriented path. Current results do not control the growth of (y_i) or of the Rule 30 center column.

## Exact finite replay

~~~js
const pf=A=>{
 if(!A.length)return 1n;
 let x=0n;
 for(let j=1;j<A.length;j++){
   const r=A.filter((_,i)=>i!==0&&i!==j).map(row=>row.filter((_,i)=>i!==0&&i!==j));
   x+=(j%2?1n:-1n)*BigInt(A[0][j])*pf(r);
 }
 return x;
};
const abs=z=>z<0n?-z:z;
let labels=[0,-1,1],A=[[0,-1,1],[1,0,1],[-1,-1,0]],bits=[1],Y=[-1n],tri=0;
for(let t=0;t<=5;t++){
 const n=A.length,k=[1n,...Y.flatMap(y=>[y,y])];
 for(let i=0;i<n;i++){
   if(A[i].reduce((s,z,j)=>s+BigInt(z)*k[j],0n))throw Error("kernel");
   const minor=A.filter((_,j)=>j!==i).map(r=>r.filter((_,j)=>j!==i));
   if(abs(pf(minor))!==abs(k[i]))throw Error("Pfaffian");
   const d=A[i].reduce((s,z)=>s+z,0);
   const left=i>0&&i%2===0?-d:d;
   if((k[i]-1n+BigInt(left))%4n)throw Error("mod4");
 }
 let cyc=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++)
  if(A[i][j]===A[j][l]&&A[j][l]===A[l][i])cyc++;
 if(cyc!==tri)throw Error("triangles");
 const w=bits;
 bits=Array.from({length:w.length+2},(_,i)=>(w[i-2]||0)^((w[i-1]||0)|(w[i]||0)));
 const s=labels.map(j=>2*bits[j+t+1]-1);
 Y.push(-BigInt(s[0])-Y.reduce((a,y,i)=>a+BigInt(s[1+2*i]+s[2+2*i])*y,0n));
 const R=bits.reduce((a,b)=>a+b,0);tri+=(R+1)*(n-R);
 const B=A.map((r,i)=>[...r,-s[i],s[i]]);
 B.push([...s,0,1], [...s.map(x=>-x),-1,0]);
 A=B;labels.push(-t-2,t+2);
}
~~~
