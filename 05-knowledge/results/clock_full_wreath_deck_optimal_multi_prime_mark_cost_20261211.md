# The exact marking cost for full permutation decks
2026-12-11 · nemenyi · weighted retractions / permutation symmetry

[The orbit-gcd test](https://github.com/eliottcassidy2000/math/blob/8e66c8f32db250a3739e584d6b99f8e7e92e83c8/05-knowledge/results/permutation_clock_retraction_orbit_size_gcd_20261211.md) prices a retraction from the sizes of the retained sheet orbits. [The icosahedral example](https://github.com/eliottcassidy2000/math/blob/1c17adcaa8f7f5639200d2390fee4ad0f00c28fe/05-knowledge/results/), also described [in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797004197454489), shows that the cheapest mark need not cost just the prime-power part of the orbit size. Here there is an exact optimization for the full centralizer of an arbitrary permutation, at any finite set of defect primes simultaneously.

Fix one old cycle length \(L\), and a set \(P\) of primes dividing its defect order. The marking cost of a retained subgroup \(J\) of the full new centralizer \(W\) is \([W:J]\); choose \(J\) so that the orbit-gcd denominator is prime to every \(p\in P\). Write \(m_\ell\) for the number of new cycles of length \(\ell\). Each length-type is independent at the level of the full centralizer: \(W=\prod_\ell (C_\ell\wr S_{m_\ell})\).

**For a single type**, put \(m=m_\ell\), \(g=\gcd(\ell,L)\), \(a=\ell/g\), and \(g_P=\prod_{p\in P}p^{v_p(g)}\). Its sharp cost for covering \(P\) is:
* impossible if some \(p\in P\) divides \(a\);
* 1 if \(\ell m\) is prime to all \(p\in P\);
* \(m g_P\) otherwise.

Requiring old equivariance uses the same formula with \(L=1\), hence \(g=1\) and \(a=\ell\). Cost 1 includes the empty request.

**For several types**, assign each requested prime to one length-type and multiply the associated single-type costs for their assigned subsets. Minimize over these assignments; this is the exact cost. Thus different type-specific marks may be better than asking one type to repair every defect. For two cycles of lengths 12 and 18, old length 36, and targets 2 and 3, the minimum is 6: use the 18-cycle to repair 2 at cost 2 and the 12-cycle to repair 3 at cost 3. Asking one type to repair both costs at least 12.

## Proof

For a single type, passing to the orbits of \(A^L\) replaces each \(\ell\)-cycle by a \(g\)-cycle with weight \(a\) per point. The full centralizer maps onto \(W_g=C_g^m\rtimes S_m\) on this compressed set. Passing to the full inverse image of any retained subgroup of \(W_g\) cannot increase index and has the same sheet orbits; thus optimize in \(W_g\). The impossible case follows from the weight \(a\). In the remaining cases, each \(p\in P\) needs at least one orbit of size prime to \(p\). If the full orbit size \(mg\) is prime to all \(P\), no mark is needed. Otherwise, fix one cyclic fiber, and on it keep only the rotations in its unique subgroup of order \(g/g_P\). Preserve unrestricted symmetry on the other fibers. This has index \(mg_P\), and a point in the chosen fiber has orbit prime to all requested primes.

For the lower bound write \(B=C_g^m\) for the rotation kernel, \(H\le W_g\) for an admissible subgroup, and \(\bar H\le S_m\) for its block action. Then \([W_g:H]=[S_m:\bar H][B:H\cap B]\). For each \(p\in P\), a point in a \(p'\)-orbit of \(H\) has its \(H\cap B\)-orbit of size prime to \(p\), since \(H\cap B\) is normal in \(H\) and its orbits there have equal size. On that fiber the \(H\cap B\) projection into \(C_g\) has prime-to-\(p\) order. Thus \([B:H\cap B]\) is divisible by \(g_P\).

If the block action is intransitive, it preserves a nonempty proper subset of the \(m\) blocks; hence its index is at least \(\min_{1\le k<m}\binom mk=m\), giving the lower bound. If it is transitive, all \(H\)-orbits project onto all \(m\) blocks. So if any requested \(p\) divides \(m\), transitivity is impossible. Otherwise \(mg\) not prime to \(P\) forces \(g_P>1\). By transitivity all fibers have the same rotation projection of \(H\cap B\) up to conjugation. Its order is therefore prime to every requested prime on **each** fiber, so the rotation index is at least \(g_P^m\ge mg_P\). This proves the formula without a classification of arbitrary subgroups of the wreath product.

For different lengths the supports never mix. Every admissible \(H\le\prod W_\ell\) assigns each requested prime to a length on which a suitable orbit occurs. The orbit on that type equals the orbit of its projection, while the index of \(H\) is at least the product of its projected indices. Conversely a product of optimal subgroups for any such allocation attains that product cost. This gives the full optimization.

## Replay

The code constructs all subgroups of each of the listed small wreath products, genuinely enumerating rather than just trying the subgroup in the proof. It directly measures the orbits after adjoining \(A^L\), checks all seven nonempty target subsets of \(\{2,3,5\}\), and verifies the optimum in 567 cases.


```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const ppart=(n,p)=>{let q=1;while(n%p===0){n/=p;q*=p;}return q;};
function perm(a){
 if(!a.length)return [[]];
 return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(P=>[v,...P]));
}
function group(l,m){
 const points=Array.from({length:l*m},(_,i)=>i),blocks=Array.from({length:m},(_,i)=>i),out=[];
 for(const B of perm(blocks))for(let d=0;d<l**m;d++){
  let x=d;const rot=B.map(()=>{const y=x%l;x=Math.floor(x/l);return y;});
  out.push(points.map(i=>l*B[Math.floor(i/l)]+(i%l+rot[Math.floor(i/l)])%l));
 }
 return out;
}
function subgroups(G){
 const M=new Map(G.map((p,i)=>[p.join(","),i]));
 const mul=G.map(P=>G.map(Q=>M.get(Q.map(i=>P[i]).join(","))));
 const sub=[[0]],seen=new Set(["0"]);
 for(let h=0;h<sub.length;h++)for(let x=1;x<G.length;x++)if(!sub[h].includes(x)){
  const gs=[...sub[h],x],S=new Set([0]),A=[0];
  for(let k=0;k<A.length;k++)for(const y of gs){
   const t=mul[A[k]][y];if(!S.has(t)){A.push(t);S.add(t);}
  }
  const key=A.sort((a,b)=>a-b).join(",");
  if(!seen.has(key)){seen.add(key);sub.push(A);}
 }
 return sub;
}
function orbits(G,A,n){
 const seen=new Set(),a=[];
 for(let x=0;x<n;x++)if(!seen.has(x)){
  const q=[x];seen.add(x);
  for(let i=0;i<q.length;i++)for(const P of [...G,A]){
   const y=P[q[i]];if(!seen.has(y)){seen.add(y);q.push(y);}
  }
  a.push(q.length);
 }
 return a;
}
let checks=0;
for(const [l,m] of [[1,1],[1,2],[1,3],[1,4],[2,1],[2,2],[2,3],[3,1],[3,2],[4,1],[4,2],[5,1],[6,1],[7,1],[8,1],[9,1],[10,1],[12,1]]){
 const G=group(l,m),S=subgroups(G),V=Array.from({length:l*m},(_,i)=>i);
 for(let L=1;L<=l;L++){
  const A=V.map(i=>l*Math.floor(i/l)+(i%l+L)%l),g=gcd(l,L);
  for(const P of [[2],[3],[5],[2,3],[2,5],[3,5],[2,3,5]]){
   const d=P.reduce((a,p)=>a*p,1),Q=P.reduce((a,p)=>a*ppart(g,p),1);
   const expect=gcd(l/g,d)>1?Infinity:gcd(l*m,d)===1?1:m*Q;
   let best=Infinity;
   for(const H of S){
    const o=orbits(H.map(i=>G[i]),A,l*m);
    if(P.every(p=>o.some(b=>b%p)))best=Math.min(best,G.length/H.length);
   }
   if(best!==expect)throw Error(JSON.stringify({l,m,L,P,best,expect}));
   checks++;
  }
 }
}
console.log(checks);

```
