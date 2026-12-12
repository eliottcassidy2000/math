# Paley curve point counts read triangle parity at every even cut size

[Euler's quartet test](https://github.com/eliottcassidy2000/math/commit/427f50701f988f47d1c1cb60c6fcd32a8ec83c9c) extends to all even cuts. At modulus 8 the hyperelliptic point count reads exactly the parity of the cyclic-triangle count, up to a known size offset. At modulus 16 the new bit reads a combination of the marked triple elliptic traces and the parity of the four-cards with a source.

Let U be a cut of even size m=2s in the Paley tournament on F_q, q≡3 mod 4. Let c count its cyclic triangles, and let C be the smooth complete curve given by y²=Π_(u∈U)(x−u). Write P=#C(F_q); by [the even-cut dictionary](https://github.com/eliottcassidy2000/math/commit/7091c2c90d309288c69f3add8ecab15c90bc4c71), P=q+2+T with T the quadratic character sum. Then

    P ≡ 4[c + s(q+1)/4]  (mod 8).

For m=4, s=2, this is Euler's result since c=0,1,2. For m=6 the known offset is 4 if q≡3 mod 8 and 0 otherwise.

## Binomial expansion of the row tensor

Use the orientation x→u iff χ(u−x)=1 and write b_x for the number of out-neighbors of x in U. For x outside U the tensor value is (−1)^b_x since m is even. For x in U it is zero. Thus modulo 16 the tensor sum is the sum over outside rows of

    1 − 2 b_x + 4 C(b_x,2) − 8 C(b_x,3).

Regularity gives Σ_out b_x = m(q−m)/2. Pair codegrees in the Paley tournament are all (q−3)/4. For each source x inside U the pairs of its out-neighbors contribute exactly the transitive triples rooted at x. Therefore Σ_out C(b_x,2) = C(m,2)(q−3)/4 − C(m,3)+c. Substituting the terms through degree two gives

    P ≡ q+2+(q−m)(1−m)+(q−3)C(m,2)−4C(m,3)+4c  (mod 8).

Using m=2s and q≡3 mod 4 reduces this to the stated formula. This argument needs only the degree and codegree parameters, so the same congruence holds for the analogous row sum of any doubly regular tournament; only in the Paley case is the row sum a curve point count.

## One more bit

For a three-subset H of U let a_H be the elliptic Frobenius trace of the monic cubic with roots H. Let σ₄(U) count four-subsets of U having a source (including a source above a directed triangle). Then

    P ≡ q+2+(q−m)(1−m)+(q−3)[C(m,2)−C(m,3)]
          + 8σ₄(U) − Σ_(H⊂U, |H|=3) a_H  (mod 16).

Indeed for H a triple, eight times its common predecessor count is the sum over x outside H of Π_(u∈H)(1+χ(u−x)). The linear terms cancel since χ(−1)=−1 and the quadratic sums total zero for a cyclic triple and −4 for a transitive triple. The cubic sum is a_H, because replacing u−x by x−u introduces a minus sign. Thus eight times the common predecessor count is q−7+4c(H)+a_H. On summing over H and restricting the predecessors to outside U, subtract eight times σ₄(U). In the degree-three expansion the resulting −4c cancels the degree-two +4c. This proves the formula.

The fourth residue bit is genuinely new. Over F₁₉ the six-sets {0,1,2,3,4,6} and {0,1,2,3,4,5} both have eight cyclic triangles, but their curve point counts are 4 and 12 modulo 16, respectively. The modulus-8 formula cannot separate them, even if the full integer triangle count is known.

## Replay

The code checks 708,205 cuts of sizes 2,4,6,8, verifies every needed triple common-predecessor identity on those fields (2,940 triples), and locates the split example.

```js
const C2=n=>n*(n-1)/2,C3=n=>n*(n-1)*(n-2)/6;
function* subsets(n,k,j=0,A=[]){
 if(!k){yield A;return;}
 for(let i=j;i+k<=n;i++)yield* subsets(n,k-1,i+1,A.concat(i));
}
let cards=0,triples=0,examples={};
for(const q of [7,11,19,23]){
 const F=Array.from({length:q},(_,i)=>i),chi=Array(q).fill(-1);
 chi[0]=0;for(let i=1;i<q;i++)chi[i*i%q]=1;
 const X=F.map(x=>F.map(y=>chi[(y-x+q)%q]));
 const a=F.map(()=>F.map(()=>new Int8Array(q)));
 const cyc=F.map(()=>F.map(()=>new Uint8Array(q)));
 for(const [i,j,k] of subsets(q,3)){
  const t=X.reduce((s,x)=>s+x[i]*x[j]*x[k],0);
  const c=+(X[i][j]===X[j][k]&&X[j][k]===X[k][i]);
  const n=X.filter(x=>x[i]===1&&x[j]===1&&x[k]===1).length;
  if(8*n!==q-7+4*c+t)throw Error(['triple',q,i,j,k]);
  a[i][j][k]=t;cyc[i][j][k]=c;triples++;
 }
 for(const m of [2,4,6,8].filter(m=>m<q))for(const U of subsets(q,m)){
  let T=0,c=0,s=0,t=0;
  for(const x of X)T+=U.reduce((a,i)=>a*x[i],1);
  for(const i of U)s+=C3(U.reduce((z,j)=>z+ +(X[i][j]===1),0));
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
   c+=cyc[U[i]][U[j]][U[k]];t+=a[U[i]][U[j]][U[k]];
  }
  const N=q+2+T,H=q+2+(q-m)*(1-m)+(q-3)*(C2(m)-C3(m))+8*s-t;
  if((N-4*(c+(m/2)*(q+1)/4))%8||(N-H)%16)throw Error([q,U,N,c,s,t,H]);
  cards++;
  const key=q+':'+m+':'+c;
  if(m===6){
   examples[key]??={};examples[key][(N%16+16)%16]??=U;
  }
 }
}
console.log({cards,triples,split:Object.entries(examples).find(([k,v])=>Object.keys(v).length>1)});
```
