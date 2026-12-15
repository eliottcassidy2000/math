# The mod-8 shared Gilbreath bank: exact cost of one borrow

This extends the [mod-4 shared row carry theorem](https://github.com/eliottcassidy2000/math/blob/3b7971cbbada3e08fd21f9c76689c1bbfb57c70f/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md). Depth is N=2^k and strip width is B=2^b, with k,b≥0. Prices below count independent bits at named physical carry sites, not arithmetic query lower bounds on actual prime signs.

For a starting integer row A, let E_j(i)=max(A_j(i)−A_j(i+1),0) for the successive absolute-difference rows. Write ΔA(i)=A(i+1)−A(i). Then A_(j+1)=ΔA_j+2E_j. Therefore modulo 8 the linear top is Δ^N A, and the carries at row j are 2 Δ^u E_j with u=N−1−j. The coefficient at offset v has valuation 1+v₂(binomial(u,v)). Thus:
- a zero-borrow offset needs E_j mod 4;
- a one-borrow offset needs E_j mod 2;
- every other offset vanishes modulo 8.

Let O(u) be the zero-borrow (submask) set and V(u) the at-most-one-borrow set, and let I=[0,B−1]. Sum the cardinalities of O(u)+I to get F_k(B), as in the prior theorem. Define Z_k(B) as the number of physical sites in V(u)+I but not O(u)+I, summed over u. Then **exactly F_k(B) sites need two bits, Z_k(B) more sites need just one**, and the rest need none. Equivalently the total is 2F_k+Z_k named bits. A site in both sets charges only two bits, since the lower bit is already part of the mod-4 read. Independent formal inputs show minimality among named-site reads: an odd coefficient modulo 4 sees all four values of E, and a nonzero even coefficient sees parity. This is about the carry bank; top-row samples are not included.

## Exact recurrence at power-of-two widths

The recurrence is
```
Z_k(B)=0                                  if k≤b+1,
Z_k(B)=3Z_(k−1)(B)+F_(k−2)(B)−B(B−1)       if k≥b+2.
```
At depth 32, width 32 still uses exactly **1,520 addresses**, now at two bits per address. At width 8 it uses **716 two-bit sites and 36 extra one-bit sites**, hence 1,468 bits on 752 sites.

**Proof.** Let M=2^(k−1), C=M/2. An index u with high bit zero contributes V(u) contained in [0,u]. For its partner M+u, 0≤u<M, subtraction gives
```
V(M+u)=V(u) ∪ (M+V(u)) ∪ { C+O(u) if u<C }.
```
Here the third term is the set when u<C and empty otherwise. In that case a single borrow crossing into the top bit must originate in the immediately preceding bit, where u has 0 and v has 1. Every lower selected bit must then be a submask of u. If there is no top borrow, the low block is simply the old at-most-one-borrow set, irrespective of whether the high bit of v is 0 or 1.

When B≥M the zero-borrow offsets fill their hull after adding I: adjacent gaps between submasks are at most the highest bit size M. Thus Z_k=0 (the trivial k=0 case is immediate). When k≥b+2, B≤C. The two ordinary copies overlap in exactly the same hull interval for O and V, because endpoints 0,u are present and the overlap lies in their two endpoint B-blocks. Thus the ordinary-copy contribution to the *difference* of counts is 3Z_(k−1). For u<C there is no overlap between the two ordinary copies. The mid copy C+O(u)+I adds F_(k−2) sites before overlaps. In each of its two intersections with the other copies the length is max(0,B+u−C), again covered by the corresponding endpoint blocks. Summing each intersection over 0≤u<C gives B(B−1)/2. This proves the recurrence.

For B=N or B=N/2 this is an especially simple result: adding one dyadic carry digit increases the precision of the old reads but does not enlarge the physical bank. The [cold-panel obstruction](https://github.com/eliottcassidy2000/math/blob/9a77f5fb9c3fe6eb2a79ae482d78298d21e5ea5b/research/gilbreath_multimodulus_cold_regions_with_hot_neighbors_20261215.md) is compatible with this calculation. Counting reads does not constrain their signs or make boundary collisions hit the unit wall.

## Replay
44 exact set counts and 1,154 mod-8 outputs on actual unedited consecutive odd-prime segments.
```js
function bval(u,v){return pop(v)+pop(u-v)-pop(u);}
function pop(n){let a=0;for(;n;n&=n-1)a++;return a;}
function R(M,B){return B<=M?B*(B-1)/2:M*B-M*(M+1)/2;}
function F(k,B){let f=B;for(let j=1;j<=k;j++)f=3*f-R(2**(j-1),B);return f;}
function extra(k,b){const B=2**b;let d=0;for(let j=b+2;j<=k;j++)d=3*d+F(j-2,B)-B*(B-1);return d;}
function comb(u){let a=[1n];for(let j=1;j<=u;j++)a.push(a.at(-1)*BigInt(u-j+1)/BigInt(j));return a;}
let counts=0;
for(let k=0;k<=7;k++)for(let b=0;b<=k+1;b++){
 let B=2**b,N=2**k, f=0,g=0;
 for(let u=0;u<N;u++){let s=new Set(),t=new Set();for(let v=0;v<=u;v++){const val=bval(u,v);if(val<=1)for(let i=0;i<B;i++){t.add(i+v);if(val===0)s.add(i+v);}}f+=s.size;g+=t.size;}
 if(f!==F(k,B)||g-f!==extra(k,b))throw Error([k,b,f,g]);counts++;
}
const prime=[];for(let n=3;prime.length<512;n+=2)if(!prime.some(p=>p*p<=n&&n%p===0))prime.push(n);
let outs=0;
for(let k=1;k<=5;k++)for(let start=0;start<48;start++){
 const N=2**k, B=2**(start%(k+1)), x=prime.slice(start,start+N+B+1).slice(1).map((p,i)=>(p-prime[start+i])/2);
 const coeff=comb(N), vals=x.slice(0,B).map((_,i)=>coeff.reduce((s,c,v)=>s+Number(c%8n)*(-1)**(N-v)*x[i+v],0));
 let row=x;
 for(let j=0;j<N;j++){const u=N-1-j, c=comb(u);
  for(let i=0;i<B;i++)for(let v=0;v<=u;v++)if(bval(u,v)<=1){const diff=Math.max(0,row[i+v]-row[i+v+1]);vals[i]+=2*((-1)**(u-v))*Number(c[v]%4n)*(diff%(bval(u,v)===0?4:2));}
  row=row.slice(1).map((a,i)=>Math.abs(a-row[i]));
 }
 if(row.some((v,i)=>(vals[i]-v)%8))throw Error('replay');
 outs+=B;
}
console.log({counts,outs,wide32:[F(5,32),extra(5,5)],narrow32:[F(5,8),extra(5,3)]});
```
