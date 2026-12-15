# Noncoprime binary marked orders are cofinite monoids with torsion

The [coprime semigroup dictionary](https://github.com/eliottcassidy2000/math/blob/986f7b13e012969e1307e7ecee35de4c465d9e84/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) extends to arbitrary binary density. The missing datum in the noncoprime case is a finite cyclic coordinate, whose height-zero subgroup measures the exact period of the marked word.

Write n=gb and k=ga, where g=gcd(n,k), gcd(a,b)=1 and 0<a<b. Define
```
E_g = {(z,j) in Z_(≥0) × Z/n : z ≡ a j mod b},
U = (a,1), V = (b−a,−1).
```
This additive monoid is isomorphic to Z_(≥0) × Z/g: choose v inverse to a mod b, retain z, and use (j−v z)/b modulo g as the second coordinate. Retaining the marked U and V is important.

Let S_j be the binary prefix counts extended by S_(j+n)=S_j+k. The cyclic-order condition is superadditivity. Put w_j=aj−b S_j, periodic mod n, and form the set of all (w_j+mb,j) with m≥0. The heights w_j are nonnegative because a lightest window has weight at most its cyclic average. Superadditivity is exactly w_(i+j)≤w_i+w_j, hence the set is a cofinite submonoid of E_g. The binary step bounds are exactly w_(j+1)≤w_j+a and w_j≤w_(j+1)+b−a. They imply U,V belong (evaluate at j=0 and at j=−1 respectively, using w_0=0). Conversely, a cofinite submonoid containing U,V contains (b,0), so it is made of rays with those step sizes. Its least heights obey the closure inequalities, give w_0=0, and U,V imply both step bounds. Reconstructing S_j=(aj−w_j)/b gives the inverse marked word.

The number of missing points, the genus of this cofinite submonoid, is
```
Σ_j [w_j−(aj mod b)]/b = Σ_j (floor(aj/b)−S_j),
```
the exact area deficit. In coprime density the finite coordinate disappears and the two marked generators reduce to k,n−k.

## The first two layers of each exact period

The height-zero part is a subgroup H of Z/g, of some size s dividing g. It acts by translation on the whole submonoid because each of its elements has an additive inverse in H. The zeros w_j are exactly the periods of the word: a zero-height element forces w_(i+j)=w_i by translation both ways, and any word period makes its own prefix attain the window average. Thus the least period is n/s. Quotienting by H gives the same construction at length n/s, with no nontrivial height-zero elements; each missing quotient point contributes s to the original deficit. Consequently, if F_g(t) is the full deficit polynomial and P_d(t) is the polynomial restricted to words of least period bd, then
```
F_g(t) = Σ_(d|g) P_d(t^(g/d)).
```

For fixed subgroup size s, the least possible deficit is **g−s**, attained uniquely by keeping every positive-height point. At exactly **g−s+s**, there is just one additional missing H-coset. It must occur at height one: if it occurred at height z≥2, it would be a sum of existing points at heights 1 and z−1. Conversely any height-one coset can be dropped, unless it contains a generator U or V of height one. Hence the count at deficit g is **g/s minus the number of distinct height-one generator cosets**. There are zero such cosets if a,b−a>1, one if exactly one equals 1, and two if a=b−a=1 except that these coincide when g/s=1. The first positive global area deficit follows by taking the largest proper s; the statement here also resolves the next layer within *every fixed period class*.

This extends the binary cyclic marked-order model. It does not compute the released Project 11 quotient. A useful next transfer is to allow more than two adjacent increments: a bounded prefix-step interval should correspond to keeping the two endpoint generators at different heights, whereas a palette with holes additionally needs nonclosure constraints.

```js
function replay(last){
 const gcd=(a,b)=>b?gcd(b,a%b):a;let tests=0; const keys=new Map();
 for(let n=2;n<=last;n++)for(let m=1;m<(1<<n)-1;m++){
   const P=[0];for(let j=0;j<n;j++)P.push(P[j]+(m>>j&1));
   const k=P[n],g=gcd(k,n),a=k/g,b=n/g;
   const w=P.slice(0,-1).map((s,j)=>a*j-b*s);
   let win=true;
   for(let i=0;i<n;i++){let s=0;for(let j=1;j<n;j++){s+=(m>>((i+j-1)%n))&1;if(s<P[j])win=false;}}
   const closed=w.every(x=>x>=0)&&w.every((x,i)=>w.every((y,j)=>w[(i+j)%n]<=x+y));
   if(win!==closed)throw Error("monoid");
   if(!win)continue;
   tests++;
   const zeros=w.map((v,i)=>v===0?i:-1).filter(i=>i>=0),d=Array.from({length:n},(_,i)=>i+1).find(d=>Array.from({length:n},(_,i)=>i).every(i=>((m>>i)&1)===((m>>((i+d)%n))&1)));
   const h=w.reduce((s,x,j)=>s+(x-(a*j%b))/b,0);
   if(zeros.length!==n/d||h%(n/d))throw Error("quotient"); const key=[n,k,zeros.length,h].join();keys.set(key,(keys.get(key)??0)+1);
 }
 for(let n=2;n<=last;n++)for(let k=1;k<n;k++){
 const g=gcd(k,n),a=k/g,b=n/g;
 for(let s=1;s<=g;s++)if(g%s===0){
  const get=h=>keys.get([n,k,s,h].join())??0, d=g/s;
  const first=g-s, forced=(a===1?1:0)+(b-a===1?1:0)-(b===2&&d===1?1:0);
  if(get(first)!==1||get(first+s)!==d-forced)throw Error([n,k,s,get(first),get(first+s),d-forced]);
 }
}
return tests;
}
if(replay(13)!==753)throw Error("replay total");
```
