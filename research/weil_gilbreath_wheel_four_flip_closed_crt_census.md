# Closed four-flip endpoint census, including the ramified wheel

For odd D≥11, let F₄(D) be the number of endpoint moments (S,Q) modulo D whose shortest reset needs four nonzero flips. The [endpoint test](https://github.com/eliottcassidy2000/math/blob/c6d05d895d9dbb6c08887beddbb3f17c26b2932d/research/gilbreath-wheel-three-flip-endpoint-census.md) tests each point via CRT collision counts, with a closed density in selected inert or split regimes. Here is a factorized count for **every** odd D, including powers of 3. In particular, for a≥3,
```
F₄(3^a) = 3^(a−1)(3^a−1)/2.
```
At D=27, 81 and 243 the counts are 117, 1080 and 9801. The limiting fraction on these prime powers is 1/6. This counts sign flips, not missed prime labels.

## Three local types, not three independent collisions

At each primary modulus q put a moment pair in one of four classes: A if some triple of phases is distinct, B if there is a nonconstant triple but none distinct, C if only constant triples are possible, and Z if no triple exists. Use the same letters for class cardinalities. Denote by (A₁,B₁,C₁) the cardinalities in the singleton locus Q=S², including the zero endpoint. A singleton is always locally admissible as (S,0,0). A pair can be padded with zero as in the source.

A globally distinct triple exists iff all local factors admit triples and either at least one is A or at least two are B. Indeed at two B factors one can arrange the repeated pair differently by locally permuting the triple. The two equality relations then share no pair of positions; CRT gives three distinct phases, even though neither factor alone had them. If there is just one B factor and all others are C, its colliding pair always survives. Define
```
collide((B_i,C_i)_i) = product C_i + sum_i B_i product_(j ≠ i) C_j.
```
The [four-flip upper bound](https://github.com/eliottcassidy2000/each-problem/blob/798182b4386329ce31d676a7c78a1dc8d8a11ec3/gilbreath/odd-wheel-one-period-four-sign-reset.md) now gives
```
F₄(D) = D² − product_i (A_i+B_i+C_i)
        + collide((B_i,C_i)_i) − collide((B₁_i,C₁_i)_i).
```
The last subtraction restores the singleton endpoints that remained inseparable by triples. It must be made on the **global** singleton locus.

## Closed table

Write q=p^a. In the inert a≥2 row use z=(p−1) sum_(1≤v<a odd) p^(a−v−1).

| Primary factor | (A,B,C) | (A₁,B₁,C₁) |
|---|---|---|
| 3 | (1,6,1) | (0,2,1) |
| 9 | (66,3,0) | (7,2,0) |
| 3^a, a≥3 | (q²−q(q−1)/6,0,0) | (q,0,0) |
| 5 | (10,10,5) | (0,4,1) |
| 7 | (28,21,0) | (1,6,0) |
| Other split prime powers, including 7^a for a≥2 | (q²,0,0) | (q,0,0) |
| Inert prime p≥11, a=1 | (p(p−1),0,p) | (p−1,0,1) |
| Inert p^a, a≥2 | (q(q−z),0,0) | (q,0,0) |

For p≠3 use the centered Eisenstein norm C'=(3Q−S²)/6. The split and inert norm counts and lifting are as in the [endpoint test](https://github.com/eliottcassidy2000/math/blob/c6d05d895d9dbb6c08887beddbb3f17c26b2932d/research/gilbreath-wheel-three-flip-endpoint-census.md) and [worst-wheel classification](https://github.com/eliottcassidy2000/math/blob/c984f31b8511fdf20ac8445d35302a2b5dd0890c/research/gilbreath-wheel-exact-three-or-four-sign-reset.md). At p=5,7 an admissible nonzero norm has six ordered solutions and the repeated-pair count is two iff C'/3 is a square. Thus exactly those nonzero norms are type B. At zero norm, 5 gives only the origin while 7 has distinct solutions. Singleton norms are C'=S²/3, so the table's singleton counts follow directly.

### Ramified calculation

If 3 does not divide S, write w=x+y and t=x−y for a candidate triple. Then
```
2Q = t²+3w²−4Sw+2S².
```
For every t there is a unique w: the equation is linear mod 3 with nonzero slope and lifts uniquely. Hence there are q triples. There are exactly one choice of the repeated phase for each marked equality, from the equation 6u²−4Su+S²=Q with the same unit derivative. No constant triple is possible. Thus this is B at a=1 and A at a≥2.

If 3 divides S, choose s with 3s=S modulo q and center. Put R=(Q−3s²)/2 modulo q; this does not depend on the choice of s. The equation for the two free centered phases becomes U²+3V²=4R by U=2x+y, V=y. A nonzero R with valuation v<a is admissible exactly when its unit part is 1 mod 3. Indeed the two valuations 2v₃(U) and 1+2v₃(V) are unequal. Remove the common even factor and, at odd valuation, interchange the variables after writing U=3U'. With a unit target the square variable has exactly two roots for every choice of the other variable. Restoring the free lift digits gives exactly 2q ordered triples whenever R≠0 is admissible, and none otherwise. For R=0 there are q triples: U and V are divisible by 3^ceil(a/2) and 3^ceil((a−1)/2) respectively.

For a given repeated pair, the count is the number of solutions to 3u²=R. It is zero at nonzero even valuation, 2·3^(t+1) at admissible odd valuation 2t+1<a, and 3^floor((a+1)/2) at R=0. The all-equal intersection contributes three triples at R=0 and none otherwise. Consequently, for a≥3 there are distinct triples for **every** admissible target. At a=2 the only additional colliding class is R=3, giving B, and at a=1 the zero-norm class gives C. At the singleton Q=S² the norm is R=3s², giving the listed singleton counts. Counting the inadmissible leading unit over every nonzero valuation gives (q−1)/2 norms for each of q/3 choices of S, proving the ramified formula.

The [signed-residue clock](https://github.com/eliottcassidy2000/abstract-structures/commit/2a954fc554ff1cdef6a43e851f0a7387c9f3b290) motivates carrying collision type with the residue; the [two-span reset card](https://github.com/eliottcassidy2000/abstract-structures/commit/b6de9c46919ebe7d85ea363dfb9d834c58eef70a) distinguishes a projected reset from a full lift; the older [Pollock norm-91 chart](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/05-knowledge/results/pollock_crt_aligned_contacts_norm91_20261210.md) uses the same quadratic algebra but asks a different distinctness question. The replay enumerates the local classes and all endpoints with up to three flips for every odd D from 11 through 255.

```js

const mod=(x,n)=>(x%n+n)%n;
function local(p,a){
 const q=p**a,H=Array.from({length:q*q},()=>0);
 for(let x=0;x<q;x++)for(let y=x;y<q;y++)for(let z=y;z<q;z++){
  const i=(x+y+z)%q*q+(x*x+y*y+z*z)%q;H[i]=Math.max(H[i],x===z?1:x===y||y===z?2:3);
 }
 const A=[0,0,0],B=[0,0,0];let Z=0;
 for(let s=0;s<q;s++)for(let Q=0;Q<q;Q++){
  const j=H[s*q+Q];if(!j){Z++;continue;}A[3-j]++;if(Q===s*s%q)B[3-j]++;
 }
 return [A,B,Z];
}
function table(p,a){
 const q=p**a;
 if(p===3){
  if(a===1)return [[1,6,1],[0,2,1],1];
  if(a===2)return [[66,3,0],[7,2,0],12];
  const Z=q*(q-1)/6;return [[q*q-Z,0,0],[q,0,0],Z];
 }
 if(p%3===1){
  if(p===7&&a===1)return [[28,21,0],[1,6,0],0];
  return [[q*q,0,0],[q,0,0],0];
 }
 if(a===1){
  if(p===5)return [[10,10,5],[0,4,1],0];
  return [[p*(p-1),0,p],[p-1,0,1],0];
 }
 let z=0;for(let v=1;v<a;v+=2)z+=(p-1)*p**(a-v-1);
 const Z=q*z;return [[q*q-Z,0,0],[q,0,0],Z];
}
function count(factors){
 const V=factors.map(([p,a])=>table(p,a)), D=factors.reduce((r,[p,a])=>r*p**a,1);
 const pr=a=>a.reduce((x,y)=>x*y,1);
 const F=u=>pr(u.map(x=>x[2]))+u.reduce((s,y,i)=>s+y[1]*pr(u.filter((_,k)=>k!==i).map(x=>x[2])),0);
 const admitted=pr(V.map(x=>x[0].reduce((s,v)=>s+v,0)));
 return D*D-admitted+F(V.map(x=>x[0]))-F(V.map(x=>x[1]));
}
function brute(D){
 const found=new Uint8Array(D*D);found[0]=1;
 for(let x=1;x<D;x++){
  found[x*D+x*x%D]=1;
  for(let y=x+1;y<D;y++){
   found[(x+y)%D*D+(x*x+y*y)%D]=1;
   for(let z=y+1;z<D;z++)found[(x+y+z)%D*D+(x*x+y*y+z*z)%D]=1;
  }
 }
 return found.reduce((s,x)=>s+1-x,0);
}
for(const [p,a] of [[3,1],[3,2],[3,3],[3,4],[3,5],[5,1],[5,2],[5,3],[7,1],[7,2],[11,1],[11,2],[13,1],[13,2]])
 if(JSON.stringify(local(p,a))!==JSON.stringify(table(p,a)))throw Error("local "+[p,a,local(p,a),table(p,a)]);
const tests=[];
for(let D=11;D<=255;D+=2){let m=D,F=[];
 for(let p=3;p<=m;p+=2){let a=0;while(m%p===0){m/=p;a++;}if(a)F.push([p,a]);}
 const N=count(F);if(N!==brute(D))throw Error("global "+[D,N,brute(D)]);tests.push([D,N]);
}
console.log(tests);

```
