# The connected subdivided double star with centers 1 and 3 has coefficient 16/9

Keep the edge between vertices labeled 1 and 3. At each center attach r disjoint arms of length two, with **no other** edges between the two sides. For this induced square-sum embedding with these two center labels prescribed, the least height is
```
H₁,₃(r) = (16/9 + o(1)) r².
```
Each center alone has coefficient one. The square sum of the two centers is the source of the loss, as in the [general adjacent-center obstruction](https://github.com/eliottcassidy2000/math/blob/ce17abfa98086f476d519c33b1e245c4dedfde18/research/ramanujan_square_sum_adjacent_prescribed_centers_two_sign_path_barrier_20261214.md). Here both the port bound and the leaf completion match.

## Lower bound: double the matching, not the center

At height H the roots in either chart are at most M=floor(√(H+3)). Cross-chart port contacts are exactly a²+b²−4 square, the same as the [center-2 port matching](https://github.com/eliottcassidy2000/math/blob/bf9ae324b839495ea8a81b4aef507226d13277d4/research/square_sum_center_two_odd_even_sum_2469_and_port_matching.md#exact-port-only-obstruction). Each disjoint root pair (a,b) in that matching gives two disjoint edges between the two charts, using the two choices of chart for a. The known matching of size M/4−O(1) thus gives M/2−O(1) disjoint cross conflicts. The two charts together retain at most 2M−M/2+O(1) roots; hence 2r≤3M/2+O(1) and H≥16r²/9−O(r).

## An asymmetric leaf parity switch

Use the common root palette t odd or 0 mod 4. Two roots in it never have squared sum minus 4 square, even if equal. For internal port conflicts remove the density-zero exceptions given by the [balanced-divisor theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) at D=2 and 6. Choose a small ε>0; restrict to t≥εM. Take one fixed large prime P>2/ε where both 2 and 6 are nonsquares, for example a sufficiently large prime P≡13 mod 24. Drop multiples of P. All leaf offsets B=h(2t+h) will be divisible by P, protecting leaves inside either one chart. A common guard cannot protect cross contacts, because 1+3 is square.

For odd t use h=Pq with q an odd prime and impose
```
t+h ≡ 2 mod 4 at center 1;
t+h ≡ 0 mod 4 at center 3.
```
For t≡0 mod 4 use h=2Pq in both charts. The resulting residues of C+B modulo 16 are:
```
                odd t          t≡0 mod 4
center 1        4 or 12         5
center 3        2 or 10         7
```
Every center–leaf sum and every cross-chart leaf–leaf sum in this table is nonsquare mod 16. The port residues are {0,8,15} and {6,14,13}, respectively, disjoint from each other and from the center and leaf labels. Cross-center port contacts, unlike cross-port contacts, require v²±2 to be square and affect only finitely many roots. The centers themselves retain their single intended edge.

## No stray port contacts

Take Q fixed and large, q in [Q,2Q], and choose R=O(PQ/ε) large enough to cover all factor gaps below.

For odd t arrange that 2t+Pq is R-rough. Also arrange that the prime factors ≤R of B+Δ, for the foreign chart shift Δ=±2, have total product bounded independently of Q, with multiplicity. This is exactly the [multishift rough-gap lemma](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md#a-finite-multishift-rough-gap-lemma), now taking the small-prime class at 2 modulo 4 to be the one prescribed above. The linear factor and both shifted expressions are odd, so this extra dyadic choice causes no rejection. By that lemma, the loss in each odd chart can be made at most εM+O(1). A same-chart contact satisfies g(2v+g)=B and g≤R. Hence g|Pq, and a proper divisor puts v>M since P and q exceed 1/ε. In the foreign chart g divides the bounded small-prime part of B+Δ, so again v>M for sufficiently large Q.

For t≡0 mod 4, put u=Pq, h=2u, and require t+u to be R-rough. The one-form version of the same prime-gap second moment applies: at P the form is a unit, at 2 it is odd, and at other small odd primes at most one gap residue is excluded; for two gap primes the forbidden t residues collide only at primes dividing their difference. This costs at most εM+O(1) roots. Now B=4u(t+u), exactly divisible by 4. A same-chart contact gap g must be even, since g odd makes g(2v+g) odd. With g=2w the equation is w(v+w)=u(t+u). Here w≤R, so w|u, and a proper divisor gives v=(u/w)t+(u²−w²)/w>M. Thus the unique contact is v=t. A foreign port contact is impossible even mod 4, since v²+B±2 is 2 or 3 mod 4.

Within a chart distinct leaves follow from private incidence. Between charts the leaf residue sets are disjoint, and all other incidences were checked above. Each chart keeps (3/4−O(ε))M−o(M) arms, with leaf labels O(M) once the prime menu is fixed. The total height is ≤M² for all sufficiently large M. Letting ε tend to zero and deleting surplus full arms yields the matching upper bound. This concerns this prescribed adjacent pair, not arbitrary connected forests or all adjacent labels.

## Exact replay

The fixture verifies the residue table and every pair of actual labels on a finite sub-bank. It explicitly drops any remaining conflicts; the rough-gap proof above, not this greedy fixture, supplies the asymptotic density.

```js
const sq16=new Set([0,1,4,9]), C=[1,3], L=[[4,12,5],[2,10,7]], U=[[0,8,15],[6,14,13]];
for(let i=0;i<2;i++){
 for(const a of L[i]){
  for(const c of C)if(sq16.has((a+c)%16))throw Error("center-leaf");
  for(const b of L[1-i])if(sq16.has((a+b)%16))throw Error("cross leaves");
  if(U.flat().includes(a)||C.includes(a))throw Error("label collision");
 }
 for(let t=0;t<16;t++)if(t%2||t%4===0){let ok=false;
  for(const w of [1,3,5,7,9,11,13,15]){
   const h=t%2?w:2*w;
   if(t%2&&(t+h)%4!==2*(1-i))continue;
   const v=(C[i]+h*(2*t+h))%16;
   if(L[i].includes(v))ok=true;
  }
  if(!ok)throw Error([i,t]);
 }
}
const M=12000,P=13,Q=17,R=4*P*Q*4;
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const PG=Array.from({length:R},(_,a)=>a+1).filter(prime),G=PG.filter(q=>Q<=q&&q<=2*Q),sq=x=>Number.isInteger(Math.sqrt(x));
const A=[[1,-1],[3,0]],cnt=[0,0];
for(let i=0;i<2;i++)for(let t=3000;t<=M;t+=17)if((t%2||t%4===0)&&t%P){
 const a=t*t-C[i];if(A.some(([v],j)=>v===a||(j!==i&&sq(a+v))))continue;
 for(const q of G){
  const u=P*q,h=t%2?u:2*u;if(t%2&&(t+h)%4!==2*(1-i))continue;
  if(PG.some(p=>(t%2?2*t+u:t+u)%p===0))continue;
  const b=C[i]+h*(2*t+h);
  if(A.some(([v])=>v===b||sq(v+b)))continue;
  if(!sq(a+b)||a===b)throw Error("intended");
  const j=A.length;A.push([a,i],[b,j]);cnt[i]++;break;
 }
}
for(let a=0;a<A.length;a++)for(let b=0;b<a;b++)if(sq(A[a][0]+A[b][0])!==(A[a][1]===b))throw Error([a,b]);
if(new Set(A.map(([v])=>v)).size!==A.length||Math.max(...A.map(([v])=>v))>M*M)throw Error("label audit");
if(cnt.join()!=="203,188")throw Error("fixture totals");
```
