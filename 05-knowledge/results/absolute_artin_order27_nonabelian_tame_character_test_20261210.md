# A character test for the nonabelian order-27 tame Artin square

Continuing [the sparse tame relator test](absolute_artin_two_bad_orbits_joint_tame_cancellation_20261210.md), [Fermat's pair-splitting criterion](https://github.com/eliottcassidy2000/math/blob/e66b4fed588e3daee6e55e53492b9c77a367158b/05-knowledge/results/fermat_tame_artin_square_splitting_graph_20261210.md), and [Euler's abelian saturated criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796907307145279).

**Finite-exact theorem.** Let the tame 3-decomposition image D be nonabelian of order 27, with inertia I. Write F=Φ(D), and let U be the support of the permutation character of a finite nonempty D-marking: the elements that fix at least one point. The local second obstruction vanishes exactly when either
1. U meets I outside F, or
2. the image of U spans D/F.

Thus it is character-determined also for the first nonabelian higher-exponent tame type. Using Euler's abelian and exponent-three cases, any zeta-identical 2-versus-3 pair on a common 3-group arithmetic source would have to use a tame decomposition image of order at least 81. This does not assert that such a pair exists or that an obstruction survives Habiro pullback.

## Reduction to five mixed pairs

If inertia had order at most 3 its conjugation by Frobenius would be trivial and D would be abelian. It therefore has order 9. Write I=⟨a⟩; Frobenius b acts by a→a^q with q residue 4 or 7 modulo 9. Since b³ is in I and fixed under this action, it is a power of a³. Replacing b by a^u b adjusts its cube by a^(3u), because 1+q+q²≡3 mod 9. Choose u to get b³=1. Then F=⟨a³⟩ and the four maximal subgroups, from the four lines in D/F, are
`I=⟨a⟩, H=⟨a³,b⟩, K=⟨ab⟩, Q=⟨ab²⟩.`
All but H are cyclic of order 9, and all subgroups of H mapping nontrivially to H/F are either H or one of three order-three subgroups conjugate to J=⟨b⟩ by powers of a. If a stabilizer contains an element of I outside F it contains I, yielding an unramified orbit and vanishing. If the primitive support lies on at most one other line, every orbit maps into the corresponding maximal quotient D/M (choose H if there is no primitive support); that quotient is cyclic of degree 3 with inertia order 3, saturated because v₃(q−1)=1. Its square is nonzero. Equivariance and contravariance of coefficient algebras imply the original square is nonzero too.

If the primitive support spans with no inertia generator fixed, the marking contains two orbits of distinct primitive types among H,K,Q, unless it already has a fixed point. The only possible pair types up to equivalence are H–K, H–Q, K–Q, J–K, J–Q. This assertion uses that a primitive subgroup in K or Q is all of that cyclic maximal subgroup. Each of the five passes the exact finite relator test below. A good pair gives a good whole marking by projection of algebras. This proves both directions.

## Exact replay

Use the augmented permutation module and relation defect from the linked sparse test, now keeping the *ordered* prefix action. Derivatives of the relation with respect to the inertia and Frobenius lifts are B−N_q(A) and 1−A^q, respectively; the simpler coinvariant replacement is not used. For this finite test q is needed modulo 27 only: generator a acts with order 9, and every lift of a in the coefficient extension has order dividing 27. Changing q by 27 also preserves N_q(A) in characteristic 3. The six remaining residues are 4,7,13,16,22,25, with ranks of the derivative spans (20,20,20,114,114) on the respective five pairs, and zero reduced relator defect in every one. The singles I,H,K,Q independently give zero, nonzero, nonzero, nonzero.
```js
function verify(q){
const p=3,mod=(x,m=p)=>(x%m+m)%m;
const co=Array.from({length:27},(_,z)=>[z%9,Math.floor(z/9)]);
const key=(x,y)=>mod(x,9)+9*mod(y,3);
const mul=(z,t)=>key(co[z][0]+(q**co[z][1])*co[t][0],co[z][1]+co[t][1]);
const inv=z=>co.findIndex((_,t)=>mul(z,t)===0);
const cyc=z=>[...new Set([0,...Array.from({length:9},(_,i)=>i).reduce(a=>[...a,mul(a.at(-1),z)],[0])])];
function action(Hs){
 const T=co.map(()=>[]);
 for(const H of Hs){
   const idx=T[0].length;
   const reps=co.map((_,i)=>Math.min(...H.map(h=>mul(i,h))));
   const arr=[...new Set(reps)].sort((a,b)=>a-b);
   const loc=i=>idx+arr.indexOf(reps[i]);
   for(const U of arr)for(let g=0;g<27;g++)T[g].push(loc(mul(g,U)));
 }
 return T;
}
const keys=[9,1,inv(9),...Array(q).fill(inv(1))];
function tres(Hs){
 const G=action(Hs),A=G[1],B=G[9],AQ=G[q%9], m=A.length-1,piv=[];
 const mark=(v,k,c)=>{let t=mod((v.get(k)||0)+c);if(t)v.set(k,t);else v.delete(k);};
 const ten=(v,a,b,c,d,k=1)=>{for(const [i,x] of [[a,1],[b,-1]])for(const [j,y] of [[c,1],[d,-1]])if(i&&j)mark(v,(i-1)*m+j-1,k*x*y);};
 const M=(v,T,i,j,k=1)=>ten(v,T[i],T[0],T[j],T[0],k);
 const red=(v,write)=>{
   while(v.size){let j=Math.min(...v.keys()),c=v.get(j),w=piv[j];
    if(!w){if(write)piv[j]=new Map([...v].map(([k,t])=>[k,mod(t*c)]));return;}
    for(const [k,t] of w)mark(v,k,-c*t);
   }
 };
 for(let i=1;i<=m;i++)for(let j=1;j<=m;j++){
    const v=new Map;M(v,B,i,j);
    for(let u=0;u<q;u++)M(v,G[u%9],i,j,-1);
    red(v,true);
    const w=new Map;M(w,G[0],i,j);M(w,AQ,i,j,-1);red(w,true);
 }
 let g=0,v=new Map;
 for(let k=0;k<keys.length;k++){
  const i=G[g][0];g=mul(g,keys[k]);const j=G[g][0];
  ten(v,i,0,j,i);if(k>=2)ten(v,j,i,j,i);
 }
 if(g!==0)throw Error("bad relator");
 red(v,false);return {size:m+1,rank:piv.filter(Boolean).length,zero:v.size===0,res:v.size};
}
const H=[0,3,6,9,12,15,18,21,24],Z=cyc(3),J=cyc(9);
const G1=[[0],H,H,H],G2=[Z,J,J,J];

const K=cyc(10), Q=cyc(19), A=cyc(1);
const tests=[[H,K],[H,Q],[K,Q],[J,K],[J,Q]].map(tres);
const singles=[A,H,K,Q].map(H=>tres([H]));
if(!singles[0].zero||singles.slice(1).some(t=>t.zero)||tests.some(t=>!t.zero))throw Error("bad");
console.log({q,ranks:tests.map(t=>t.rank),singles:singles.map(t=>[t.rank,t.zero])});

}
for(const q of [4,7,13,16,22,25])verify(q);
```
