# Balance the syndrome buckets before asking the quadratic apex

The [one-check opening](https://github.com/eliottcassidy2000/math/blob/e93cf4a3403dfbfcf08fed84921ff1d4b56bbfe0/research/nemenyi_quadratic_apex_one_lie_arbitrary_rank_parity_first_20261215.md) reads one shore of x·y and its parity. Instead allow several check bits, without asking each check to identify a lie by itself. This improves rank 16 from 14 to **13** adaptive XOR reads. The optimal cost is proved within the stated family of openings; it need not be globally optimal among interleaved or mixed adaptive openings.

Let r≥2 be the number of shore bits (polar rank 2r). A fixed opening reads all r coordinates of x and h≥1 binary linear checks of x. Require that every possible single wrong opening reply produces a nonzero syndrome. Repeated continuation queries are allowed. Include an optional radical bit z in the target if desired.

## Exact cost in this family

The worst-case cost, optimized over h and its check matrix, is
```
r + H + 1,   H = smallest integer ≥3 with r ≤ 2^H − H − 2.
```
Choose h=H−2. This always allows a design with at most four candidate lie locations per nonzero syndrome.

For fixed h, form h-bit syndrome columns for each of the r data replies, together with the h distinct unit columns for the h check replies. All data columns must be nonzero. Assign data columns to balance the loads, starting with the unit columns already placed. This attains the smallest possible maximum bucket
```
m = ceil((r+h)/(2^h−1)).
```
Indeed the h unit columns are in different buckets; using any least populated bucket maintains loads within one of each other. A nonzero syndrome fixes a list of candidate x values, one for each location: toggling the corresponding data coordinate, or keeping the reported x if a check was wrong. Once the syndrome is nonzero the lie was spent, so label the candidates and read their binary indices using ceil(log₂ m) linear queries on x with known offsets. These queries exist since the candidates differ from the reported x by distinct unit vectors or zero. Then one clean linear query evaluates the selected form in y and optionally z. On zero syndrome the opening was accurate and three offset versions of the selected form suffice against the unspent lie. For r≥2 they can be made distinct by using the offsets 0,x_1,x_2.

For the matching lower bound at fixed h, the zero-syndrome branch needs three remaining probes for a reported x at which the output can vary: two replies can always be made consistent with one lie for two inputs of different outputs. In a worst nonzero bucket there are m distinct values x=a or a+e_j. For r≥4 choose a with weight at least four (for a radical z this choice is unnecessary). At each clean continuation step maintain the surviving x labels and affine y,z spaces with common direction. If the query increases the rank k of the remaining-variable forms, both answers preserve every surviving label. Otherwise choose an answer keeping at least half. After d steps at least m/2^(d−k) labels survive. A constant-output leaf requires the output form of each label to lie in the k-dimensional queried span. The forms are affinely independent; none vanishes; and no three sum to zero (since a has weight ≥4, or all radical coordinates are 1). Thus the leaf holds at most 2^(k−1) labels for k≥1: at k=1 at most one, at k=2 at most two, and at k≥3 affine independence gives k+1≤2^(k−1). No leaf with k=0 is possible. Therefore d≥1+ceil(log₂ m). This is the [one-check lower-bound method](https://github.com/eliottcassidy2000/math/blob/e93cf4a3403dfbfcf08fed84921ff1d4b56bbfe0/research/nemenyi_quadratic_apex_one_lie_arbitrary_rank_parity_first_20261215.md) applied to a syndrome bucket rather than all r+1 locations. At r=2,3 the passing branch alone proves the optimized lower bound (also known [globally at these ranks](https://github.com/eliottcassidy2000/math/blob/ee57b5b5a0e8b1040afad92b17f045f19f218ae7/research/gilbreath_quadratic_apex_one_lie_analytic_rank_bound.md)).

Set l=max(2,ceil(log₂ m)). Budget r+h+l+1 is possible exactly when r+h≤(2^h−1)2^l. For fixed H=h+l this means r≤2^H−2^l−H+l, which is largest at l=2. This gives the claimed optimal opening. In particular one need not tolerate a long ambiguity search after a failed check: spending enough check bits initially lets the failure branch use at most **two** diagnosis probes and one evaluation, matching the three continuation probes on success.

At shore sizes 2,3,4,8,16,32,64 the optimized totals are 6,7,9,13,22,39,72. At r=8 this improves the single-check total of 14; at r=16 it improves 23 to 22. The dual comparison with [the seam/Witt carry dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/57be2edb53d5bf5a3ebf4489b4d715c7b1abbe6f) concerns the screened binary quadratic, not primes. The [fixed-coordinate interval multicover](https://github.com/eliottcassidy2000/math/blob/22d5c0e7863e4a2d4ea1a89014fa7b90415bc24b/research/gilbreath_cap_six_wall_certificate_coordinate_fault_distance.md) prices a different kind of preselected bank; the [two/three-prime Frobenius acquisition split](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md) supplied the idea of balancing occupancy of diagnostic buckets.

The replay covers 150,864 no-lie and one-lie scenarios, with and without a radical coordinate.

```js
console.log((()=>{
let checks=0;const xor=n=>{let s=0;for(;n;n&=n-1)s^=1;return s;};
const lg=n=>Math.ceil(Math.log2(n));
function make(r){
 let H=3;while(r>2**H-H-2)H++;const h=H-2, sz=(1<<h), C=Array(sz).fill(0),cols=[],V=[];
 for(let j=0;j<h;j++)C[1<<j]++;
 for(let i=0;i<r;i++){let s=1;for(let k=2;k<sz;k++)if(C[k]<C[s])s=k;C[s]++;cols.push(s);}
 for(let j=0;j<h;j++){let w=0;for(let i=0;i<r;i++)if(cols[i]>>j&1)w|=1<<i;V.push(w);}
 if(Math.max(...C)>4)throw Error("bucket");
 return {H,h,cols,V};
}
function run(r,rad,ask){
 const {H,h,cols,V}=make(r);let a=0,s=0;
 for(let i=0;i<r;i++)a|=ask(1<<i)<<i;
 for(let j=0;j<h;j++)s|=(ask(V[j])^xor(a&V[j]))<<j;
 let L=(a<<r)|(rad<<(2*r));
 if(!s){if(!L)return 0;return +(ask(L)+(ask(L|1)^(a&1))+(ask(L|2)^((a>>1)&1))>=2);}
 const E=[];if((s&(s-1))===0)E.push(-1);for(let j=0;j<r;j++)if(cols[j]===s)E.push(j);
 let index=0;for(let j=0;j<lg(E.length);j++){
   let m=0;for(let k=0;k<E.length;k++)if((k>>j&1)&&E[k]>=0)m|=1<<E[k];
   index|=(ask(m)^xor(a&m))<<j;
 }
 if(E[index]>=0)a^=1<<E[index];
 L=(a<<r)|(rad<<(2*r));
 return L?ask(L):0;
}
let state=123;function next(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state;}
for(let r=2;r<=13;r++)for(let rad=0;rad<=1;rad++){
 let length=1<<(2*r+rad),bank=r+make(r).H+1,A=(1<<r)-1;
 for(let j=0;j<Math.min(length,512);j++){let x=length<=512?j:(next()&(length-1));for(let lie=-1;lie<bank;lie++){
 let i=0;let actual=run(r,rad,m=>xor(m&x)^+(lie===i++));
 let wanted=xor((x&A)&(x>>r&A))^(x>>(2*r)&rad);
 if(i>bank||wanted!==actual)throw Error(JSON.stringify({r,rad,x,lie,actual,wanted}));checks++;
 }}
}
return {checks,bench:[2,3,4,8,16,32,64].map(r=>[r,r+make(r).H+1])};
})());
```
