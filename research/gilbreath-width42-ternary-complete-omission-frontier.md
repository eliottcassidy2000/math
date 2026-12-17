# The complete width-42 ternary Lucas omission frontier

Retain the [width-42 ternary indexed Lucas observer](https://github.com/eliottcassidy2000/math/blob/a165e9f962778573e12b84204a067dc4339bc7de/research/heraclitus_ternary_lucas_two_omissions_per_site_exact_census.md): depth 41 on a circle of 81 sites, with 24 visible sites per window. Starts are distinct. If each site may lose at most t reports, write t=8r+s with 0≤s<8, 0≤t≤24. The exact maximum number of starts that can be omitted is

```
27r + b[s],       b = (0,1,5,9,13,15,19,22).
```

For example 21-fold coverage (t=3) takes **72 of 81** distinct starts; 20-fold takes **68**; 19-fold takes **66**. This extends the earlier t=1 and t=2 results to the entire frontier, not to integer apex visibility or the prime-2 wall.

## Quotient by the full low digit, then use two parity scales

The support is {0,1,2}+3S with S={0,1,3,4,9,10,12,13} on Z/27. Write an omitted start 3h+r' with r'∈{0,1,2}, and let m_h count the omitted starts over h, so 0≤m_h≤3. At target 3i+2 the omitted coverage is exactly (1_S*m)_i. Thus the projected **multiset** gives a necessary bound even for unaligned physical choices. Conversely a projected witness with no repeated h lifts by putting every start at 3h in one low-digit class: each target phase then has the same coverage pattern. A full class of 27 starts, at any one phase, adds exactly 8 uniformly throughout the 81 sites.

Put d_i=t−(1_S*m)_i≥0. In Z[z]/(z^27−1),
```
T(z)=(1+z)(1+z^3)(1+z^9),     d=t·1−Tm .
```
Modulo z^9−1 the last factor is 2, so every aggregate deficit D_j=Σ_(i≡j mod9)d_i has parity t. Modulo z^3−1 the last two factors are 4, so each aggregate E_j=Σ_(i≡j mod3)d_i is congruent to 9t mod 4. Each E_j is at least 3(t mod2), by the first condition. These two lower bounds on deficit sums yield the displayed frontier immediately from 8Σm=27t−Σd, except when s=2, where they permit one more omission than is possible.

## The exceptional residue s=2

If t=8r+2 and an extra omission were possible, the total deficit would be 6. There would be deficit 2 at one site in each residue class mod3, and zero everywhere else: each E_j must be 2, and each summand D_j must be even. There are 9³ possibilities. Invert T on the odd circle using
```
(1+z^b)·Σ_(j=0)^(27/b−1) (−1)^j z^(bj) = 2,    b=1,3,9.
```
The unique projected vector is (t·1−A*d)/8, where A is the product of the three alternating sums. For all 729 deficit choices and all three relevant r=0,1,2, this vector has a coordinate outside [0,3]. The exact small check is below. This tests multiplicities, not merely distinct projected starts.

## Construction and replay

Use the checked distinct projected set for s, plus r complete low-digit classes. The critical point is that witnesses for each residue s use only one class, so they are disjoint from the uniform full classes. No cyclic-bank search on 81 starts is needed.

```js
const N=27,S=[0,1,3,4,9,10,12,13], B=[0,1,5,9,13,15,19,22];
const W=[
 [],
 [0],
 [0,1,8,14,20],
 [0,1,6,8,12,14,16,20,22],
 [0,2,4,6,8,10,12,14,16,18,20,22,24],
 [0,1,2,3,4,5,7,9,11,15,16,17,21,23,25],
 [0,1,2,3,5,7,8,9,10,12,14,15,16,18,20,21,22,23,25],
 [0,1,2,4,5,6,7,8,10,11,12,13,15,16,17,18,20,21,22,23,24,26]
];
for(let s=0;s<8;s++){
 const R=Array(N).fill(0);
 for(const x of W[s])for(const j of S)R[(x+j)%N]++;
 if(new Set(W[s]).size!==B[s]||Math.max(...R)>s)throw Error("witness "+s);
}
const mod=x=>(x+N)%N;
const mul=(a,b)=>a.reduce((c,v,i)=>{for(let j=0;j<N;j++)c[(i+j)%N]+=v*b[j];return c;},Array(N).fill(0));
let A=[1,...Array(N-1).fill(0)];
for(const b of [1,3,9]){
 const p=Array(N).fill(0);
 for(let j=0;j<N/b;j++)p[b*j]=(-1)**j;
 A=mul(A,p);
}
const T=Array.from({length:N},(_,x)=>+S.includes(x));
if(mul(T,A).join()!==[8,...Array(N-1).fill(0)].join())throw Error("inverse");
for(let a=0;a<N;a+=3)for(let b=1;b<N;b+=3)for(let c=2;c<N;c+=3)
 for(let r=0;r<3;r++){
  const m=A.map((_,x)=>(8*r+2-2*(A[mod(x-a)]+A[mod(x-b)]+A[mod(x-c)]))/8);
  if(m.every(v=>Number.isInteger(v)&&v>=0&&v<=3))throw Error("extra omission");
 }
```

Here two nested projections retain enough arithmetic to price every tier apart from one explicit inverse check. The pair clique and triple obstruction are still useful for classifying optimal banks up to rotation; the frontier itself does not determine those multiplicities.
