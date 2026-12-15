# Six fresh reads are necessary and sufficient for one wrong hinge reply

The [existing six-read construction](https://github.com/eliottcassidy2000/math/blob/26281744df08ed55bd85fc8478ec2ad8b00cf081/research/project11-hinge-fresh-one-lie-six-read-bound.md) is sharp **without a supplied common scalar**, when a fresh direction means a phase/projective-covector pair not previously used on that branch. Repeating a nonzero scalar multiple is a repeated measurement in this model. This is a certified finite search, not an asymptotic lower bound or a statement about the Lean witness.

The [actual affine quotient normal form](https://github.com/eliottcassidy2000/math/blob/0588c55a6f05d6d678fc72bdea750d18a5d5e0e0/research/project11_frobenius_hinge_nonsplit_affine_symmetry.md) allows the two junctions to be placed at (1,0) and (−1,0); the off-hinge pencils have ordinary slopes ±1 and ±2 (inversion permutes each pair in F5). Let z be the common normal minus its prescribed reply. A complement to the common normal pulls back the quotient coordinates x,y independently of z. The observed rank is three, so every triple (x,y,z) occurs; the invisible source directions do not affect any legitimate read.

Normalize the reference to zero for every read. At each phase the six projective choices are z and L_j(x,y)+kz, k∈F5, where for the hinge L=y and for a pencil L=y−m(x−x₀). This is the whole rank-two plane of legitimate covectors, not a restriction to the transverse forms. Freshness is preserved by the affine reframe and by rescaling.

For the exact search keep sets A,B of honest competitor triples using zero and one disagreements so far, respectively, and the number r of nonzero replies along the reference hypothesis. For observed reply b let M be the exact competitor set predicting b. Then A'=A∩M and B'=(B∩M)∪(A∖M). A leaf decides if r>1 or A∪B is empty. After r=1, nonzero replies cannot confuse the reference, so only the zero continuation needs checking. The following recursively checks every legal fresh read and reply. It rules out five reads and gives a check independent of an input tape or external runtime library.

```js
const mod=x=>(x%5+5)%5, pts=Array.from({length:125},(_,i)=>[i%5,Math.floor(i/5)%5,Math.floor(i/25)]);
const lines=[[0,0],[1,1],[-1,1],[2,-1],[-2,-1]];
const banks=lines.flatMap(([m,x0])=>Array.from({length:6},(_,k)=>{
 const v=Array(5).fill(0n);
 pts.forEach(([x,y,z],i)=>v[mod(k===5?z:y-m*(x-x0)+k*z)]|=1n<<BigInt(i));
 return v;
}));
const all=(1n<<125n)-1n,bad=new Set;
function possible(A,B,r,used,d){
 if(r>1||!(A|B))return true;
 if(!d)return false;
 let key=[A,B,r,used,d].join(':');
 if(bad.has(key))return false;
 for(let i=0;i<30;i++)if(!(used>>i&1)){
   let ok=true;
   for(let b=0;b<(r?1:5);b++){
     let M=banks[i][b];
     if(!possible(A&M,(B&M)|(A&(all^M)),r+(b!==0),used|(1<<i),d-1)){ok=false;break;}
   }
   if(ok)return true;
 }
 bad.add(key);return false;
}
if(possible(all,0n,0,0,5)||bad.size!==31956)throw Error("five-read lower bound");
if(!possible(all,0n,0,0,6))throw Error("six-read upper bound");
console.log("exact optimum: six");
```

For the constructive upper bound, read the four noncentral L_j. If exactly one disagrees, at phase j, read L_j+z and L_j+2z. A competitor that could still mimic the reference must use its lie among the other three (those three lines do not meet), so it has to match both new replies. Matching both forces z=0 and L_j=0, contradicting its earlier nonzero j-th reply without another lie. If no disagreement occurred the reference already wins; if there are at least two the reference cannot be the true hypothesis. This agrees with the search but does not require it.

In particular, buying the common scalar in advance changes the exact problem: the known-common-scalar five-fresh-read strategy is not automatically portable to the actual shared-normal chart. The [zero shared numerical read result](https://github.com/eliottcassidy2000/math/blob/1b119b3652f9212a5420ce69926a78412173090f/research/project11-hinge-zero-shared-native-covectors.md) is a separate issue, since here the separation is named.

## A single ruled-out scalar value buys the fifth fresh read

Full calibration is unnecessary. Suppose the possible competitor values of z omit any one **known nonzero value** s. Read the four noncentral L_j as before. On a singleton disagreement r≠0 at phase j, read the fresh form L_j−(r/s)z. A coherent competitor compatible with the reference still must spend its lie on the other three initial replies, since their three lines have no common point. Therefore at phase j it really had L_j=r. It could match the reference's final zero only if z=s, which is excluded. Thus five suffice. Five are necessary since the z=0 submodel already requires five with repetitions, as in the [adaptive known-center budget](https://github.com/eliottcassidy2000/math/blob/a166a85e6313ddb08b0be01e3f8be810d7ebf3e3/research/project11_hinge_adaptive_faults_and_universal_phase_budget.md). For any admissible calibration set containing zero, a proper set therefore gives exactly five, while the whole field gives exactly six.

The retry depends on the actual nonzero response r. It is projectively fresh because r/s≠0 and z is independent of L_j. This is not a claim that the original Lean chart supplies such an exclusion; it is the exact amount of side information that suffices in this observer.
