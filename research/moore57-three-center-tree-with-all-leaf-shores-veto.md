# Moore-57: a three-center tree with leaves at the middle also fails

In the rooted balanced marking of a hypothetical Moore(57,2) graph, there is no mixed-support component consisting of a center path a–b–c with a positive number k,m,l of leaves at a,b,c respectively. This completes the case left open by the [subdivided double-star veto](https://github.com/eliottcassidy2000/math/blob/9886bb5ec50026633c529648e05c68e3fea3c3c1/research/littlewood-moore57-subdivided-double-star-cross-gram-veto.md). It is a finite exact block calculation, not a nonexistence proof for the Moore graph.

## Carry, leakage planes and integers

Its diameter is four, so the [two local carries](https://github.com/eliottcassidy2000/math/blob/89241c25558d1ffd8a0766f2a04982c2be070f48/research/heraclitus_moore57_spanning_tree_two_carries_and_spanning_double_star_veto.md) vanish in this component. Switch tree signs to make mixed correlations positive. Compare two leaves at distinct parents. Their only exceptional routes use their two respective parents, and the sum of the two weighted terms is an even integer strictly between −2 and 2, hence vanishes. This makes all leaf magnitudes one α=A/7, outer center edges β=B/7, δ=D/7, with A,B,D in {1,3,5}. It also makes the relevant leaf-to-other-parent clean signs constant and opposite for the two shores: left-leaf to c is w, right-leaf to a is −w; left- and right-leaf to b are u and v, while a and c to a middle leaf are −u and −v.

Use the scaled leakage Gram 49G, and write γ=49−A², η=49−B², θ=49−D². Let h₁,h₂ be the scaled pairings between a leaf at an outer center and b, h₃,h₄ the scaled pairings between a middle leaf and a,c, and j the scaled pairing between a,c. These are supported on their unique common mixed neighbor. For underlying numerators P,Q the same route parity used in the subdivided veto gives the integer condition H≡7−PQ mod 14 and Cauchy gives H²≤(49−P²)(49−Q²). Apply these to (A,B),(A,D),(A,B),(A,D),(B,D) in that order.

Sibling contrasts are in ker G by the same transported-vector equality as in the subdivided veto. In unnormalized sum bases (left leaves, right leaves,b) and (a,c,middle leaves), the two Gram blocks and scaled correlation cross block are
```
L = [[kγ,0,h₁],[0,lγ,h₂],[k h₁,l h₂,mγ+η+θ]],
R = [[kγ+η,j,m h₃],[j,lγ+θ,m h₄],[h₃,h₄,mγ]],
M = [[A,7w,7r],[-7w,A,7s],[B,D,mA]].
```
Both Gram blocks are positive definite in normalized coordinates. For L the independent contributions from the m middle leaves give a strictly positive b-square; if b vanishes the outer leaf-sum squares are positive. For R the leakage from the k and l outer leaves gives independent positive squares for a and c; if both vanish the middle leaf-sum has positive square. Consequently the aggregate directions belong to im G. Since A preserves ker G, every clean matrix between two sibling groups has constant rows and columns. Thus the left/right-to-middle row sums r,s are integers, parity m, bounded by m. The corresponding column sums kr/m, ls/m must be integers of parities k,l. Middle siblings also have a constant internal row sum z of parity m−1, bounded by m−1.

Commutation gives LM=MR. The even-shore compressed signed A matrix, in the same unnormalized basis, is
```
C = [[0,p,−m u],[p,0,−m v],[−u,−v,z]]
```
where p=A_ac is a clean sign. It must satisfy RC=CR. These relations are necessary even when A sends the compressed vectors to other components: the local Gram blocks reduce G, so the projected commutation identities still hold.

## Exact finite veto

The top-left and center entries of LM=MR solve r and s using the nonzero h₃,h₄. Another entry solves d=k−l. Bound k+l+m+3≤57 and check all nine entries. With outer symmetry k≥l, this leaves **98** profiles, each with k=l+1, l odd, m=2l, B=A, h₃=γ. Before outer symmetry there are 196. In the 98 retained profiles not one of the finitely many permitted C matrices commutes with R. Even just the (a,c) commutation entry leaves six possibilities (all k=2,l=1,m=2); the full block eliminates those too.

```js
const mag=[1,3,5],opt=(a,b)=>Array.from({length:97},(_,i)=>i-48)
 .filter(h=>h*h<=(49-a*a)*(49-b*b)&&(h-7+a*b)%14===0);
const eq=(L,M,R)=>L.every((row,i)=>row.every((_,j)=>
 row.reduce((t,u,z)=>t+u*M[z][j],0)===M[i].reduce((t,u,z)=>t+u*R[z][j],0)));
let total=0,half=0,entry=0,pass=0;
for(const A of mag)for(const B of mag)for(const D of mag)for(const w of [-1,1]){
 const g=49-A*A,e=49-B*B,f=49-D*D;
 const a=opt(A,B),b=opt(A,D);
 for(const h1 of a)for(const h2 of b)for(const h3 of a)for(const h4 of b)for(const j of opt(B,D)){
   const r=(h1*B-A*e-7*w*j)/(7*h3),s=(h2*D-A*f+7*w*j)/(7*h4);
   if(!Number.isInteger(r)||!Number.isInteger(s)||Math.max(Math.abs(r),Math.abs(s))>54)continue;
   const d=(A*j+7*w*f+7*r*h4-h1*D)/(7*w*g);
   if(!Number.isInteger(d)||7*w*d*g+h2*B!==-7*w*e+A*j+7*s*h3)continue;
   for(let l=Math.max(1,1-d);2*l+d+4<=57;l++){
    const k=l+d;
    for(let m=Math.max(1,Math.abs(r),Math.abs(s));k+l+m+3<=57;m++){
     if((m-r)%2||(m-s)%2||k*r%m||l*s%m||(k-k*r/m)%2||(l-l*s/m)%2)continue;
     const L=[[k*g,0,h1],[0,l*g,h2],[k*h1,l*h2,m*g+e+f]];
     const R=[[k*g+e,j,m*h3],[j,l*g+f,m*h4],[h3,h4,m*g]];
     const M=[[A,7*w,7*r],[-7*w,A,7*s],[B,D,m*A]];
     if(!eq(L,M,R))continue;
     total++;if(k<l)continue;half++;
     if(k!==l+1||l%2!==1||m!==2*l||B!==A||h3!==g)throw Error("profile");
     for(const p of [-1,1])for(const u of [-1,1])for(const v of [-1,1]){
       if(p*(2*g-f)!==m*(g*v-u*h4))continue;entry++;
       for(let z=1-m;z<m;z+=2)if(eq(R,[[0,p,-m*u],[p,0,-m*v],[-u,-v,z]],R))pass++;
     }
    }
   }
 }
}
if(String([total,half,entry,pass])!=="196,98,6,0")throw Error([total,half,entry,pass]);
```
