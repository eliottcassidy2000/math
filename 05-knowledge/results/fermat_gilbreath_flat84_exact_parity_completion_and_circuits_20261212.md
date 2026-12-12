# Exact local completion for the 128-slot flat-row-84 parity phase

2026-12-12. [Nemenyi's paired filter](https://github.com/eliottcassidy2000/math/commit/4b4057b2a45d91fc2770f50777f7b1fa7c32034c) uses common 128-periodic parity and physical gap constraints. This note gives a complementary exact test for the full binary recurrence, on arbitrarily scattered known phase slots. It does not enforce physical gaps or improve the wheel cutoff by itself.

## Which code is being tested

Write w_i=((p_i−1)/2) mod 2 for the parity read at **selected rank i**, not at physical offset i. After the first differences of odd primes all rows are even; after dividing those rows by two and reducing modulo two, taking an absolute difference is the same as the F2 operator Δ=1+S, where S shifts selected rank by one. Consequently flat row 84 forces Δ^85 w=0. The argument is necessary modulo two only. A finite run satisfying this recurrence extends uniquely from any 85 consecutive values to a bi-infinite word, and Δ^128=1+S^128 forces its 128-periodicity. We work on one such phase. Repeated observations of the same slot must first agree.

For i modulo 128 set d_i=w_i+w_(i+64). For w in the code, d is 32-periodic because Δ^96 w=0. This is exactly the set of 32 even-parity quartets on positions j,j+32,j+64,j+96, j=0,…,31. Each quartet can be read as two opposite pairs whose XORs must agree. Put e_i=d_i+d_(i+16), now 16-periodic. The remaining condition is

    e_i+e_(i+4) = g for all i,

for one common bit g: indeed e_i+e_(i+4)=Δ^84 w_i and Δ annihilates a constant. Conversely these quartet and e conditions imply Δ^85 w=0. Equivalently for each r=0,1,2,3, the four values e_(r+4j) (j=0,1,2,3) form (a_r,a_r+g,a_r,a_r+g). This is a nested parity system with no Gaussian elimination required.

## Exact feasibility and the number of completions

An opposite pair is complete when both sites are known. Each quartet with at least one complete opposite pair fixes its d; with two complete pairs, reject a discrepancy. A value e_i is fixed if both its d inputs are fixed; otherwise it can be chosen arbitrarily, independently before the final comparisons, since each d participates in exactly one of the 16 e's.

For each residue r and each parity j mod 2, compare the fixed e's there. Reject disagreement. If both parity classes in a residue supply a value, they fix g by their XOR. Reject disagreement between residues. If no such rejection occurs, pick any allowed g, then any allowed a_r, then the free d's and finally the individual unknown w bits; these steps show sufficiency.

For a fixed observed mask define:

- Z = number of complete four-site quartets;
- k_(r,b) = number (0, 1 or 2) of fixed e's among the two e-slots of parity b in residue r;
- T = number of residues in which both k_(r,0) and k_(r,1) are nonzero.

Then the rank of the constraints on the observed bits is exactly

    R = Z + sum_(r,b) max(k_(r,b)−1,0) + max(T−1,0).

To see independence, first choose one opposite pair for each fixed d and normalize the second complete pair against it, producing the Z independent checks. The surviving fixed d's use disjoint pairs and have freely specifiable XORs. The fixed e's likewise have freely specifiable XORs since they use disjoint choices of d. Comparing within parity classes and then comparing the inferred g's eliminates one independent bit per check. On the full 128-site mask the rank is 32+8+3=43 and the dimension is 85. Thus a compatible set of m known slots has exactly 2^(85−m+R) completions.

## Exactly which minimal conflicts can occur

The inclusion-minimal supports of parity checks (and hence of inconsistent partial assignments) are:

| Weight | Number | Form |
|---|---:|---|
| 4 | 32 | One complete quartet. |
| 8 | 128 | Two fixed e's in the same parity class of one residue. |
| 16 | 24,576 | A comparison of two inferred g's from different residues. |

A fixed e needs one complete opposite pair in each of two quartets; each such d has two possible pair choices. A weight-eight comparison therefore has 4×2×2^4 variants. For weight sixteen choose two of four residues, one of two e-slots from each parity class in each residue, and a pair choice at each of eight quartets. This gives binomial(4,2)×2^4×2^8. Each listed check is minimal: the larger checks use at most one opposite pair per quartet, and the largest checks use one e per parity class at each of the two residues. Thus they contain no shorter listed check. The exact feasibility rule above ensures no other minimal contradiction exists. In particular four scattered slots can already kill a candidate that passes a pure period check; observing the first 48 consecutive slots alone never exposes a complete opposite pair.

## Exact artificial erasure law

If each phase slot is observed independently with probability p, and the reported bits are independent fair bits, compatibility conditional on the mask is 2^(-R). This is a toy noise model, not a prediction about the parity distribution of consecutive primes or wheel survivors.

Define

    Q=1−p^4/2,             L=2p²−3p^4/2,
    V=L²,                 U=Q²−V,
    W0=U²,                W1=2UV+V²/2,
    B=W1²,                A=(W0+W1)²−B.

Here Q is the compatibility-weighted mass of one quartet, and L is the weighted mass with d fixed. Thus V and U are the weighted masses of a fixed or unfixed e. For two e-slots of the same parity, W0 is the unforced mass and W1 the forced mass, including the extra factor 1/2 for two fixed values. In a residue class B forces g and A does not. Combining the four residues, with a factor 2^(-(T−1)_+) if T of them force g, gives

    Pr(compatible) = 2 (A + B/2)^4 − A^4.

At p=1/2 this is about 0.3115775364; at p=1 it is exactly 2^(-43). For a fixed number m of uniformly chosen slots the corresponding probability is the x^m coefficient of (1+x)^128 times this polynomial evaluated at p=x/(1+x), divided by binomial(128,m).

The replay checks 3,400 partial phases against elimination on all 128 literal Δ^85 tap rows and validates all 24,736 minimal support masks against the local rank/feasibility rule. This gives an independent phase test for gap-search implementations, not a new bound on actual primes or an absolute-shtuka construction.

```js

const bit=Array.from({length:128},(_,i)=>1n<<BigInt(i)),full=(1n<<128n)-1n;
const H=bit.map((_,i)=>Array.from({length:86},(_,k)=>k).filter(k=>(k&85)===k).reduce((s,k)=>s^bit[(i+k)%128],0n));
function gauss(K,W){
 const B=Array(128).fill(0n),R=Array(128).fill(0),unknown=full^K;
 let r=0,ok=true;
 const parity=x=>{let v=0;while(x){x&=x-1n;v^=1;}return v;};
 for(const row of H){
  let x=row&unknown,y=parity(row&W&K);
  for(let j=0;j<128&&x;j++)if(x&bit[j]){
   if(!B[j]){B[j]=x;R[j]=y;r++;x=0n;y=0;break;}
   x^=B[j];y^=R[j];
  }
  if(y)ok=false;
 }
 return [ok,43-r];
}
function local(K,W){
 const D=Array(32).fill(-1);let rank=0,ok=true;
 const has=i=>Boolean(K&bit[i]), val=i=>Number(Boolean(W&bit[i]));
 for(let j=0;j<32;j++){
  if(has(j)&&has(j+64))D[j]=val(j)^val(j+64);
  if(has(j+32)&&has(j+96)){
   const d=val(j+32)^val(j+96);
   if(D[j]>=0){rank++;if(D[j]!==d)ok=false;}else D[j]=d;
  }
 }
 let g=-1;
 for(let r=0;r<4;r++){
  const e=[-1,-1];
  for(let k=0;k<4;k++){
   const i=r+4*k;if(D[i]<0||D[i+16]<0)continue;
   const v=D[i]^D[i+16],p=k%2;
   if(e[p]>=0){rank++;if(e[p]!==v)ok=false;}else e[p]=v;
  }
  if(e[0]>=0&&e[1]>=0){
   const m=e[0]^e[1];if(g>=0){rank++;if(g!==m)ok=false;}else g=m;
  }
 }
 return [ok,rank];
}
let seed=39512335,rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%n;
let yes=0,checks=0;
for(let w=0;w<3400;w++){
 let K=0n,W=0n;
 const p=w%101,v=Array.from({length:85},()=>rnd(2));
 if(w%2)for(let j=85;j<128;j++){
  let a=0;for(let k=0;k<85;k++)if((k&85)===k)a^=v[j-85+k];v[j]=a;
 }
 for(let j=0;j<128;j++)if(rnd(100)<p){K|=bit[j];if(w%2?v[j]:rnd(2))W|=bit[j];}
 const A=local(K,W),B=gauss(K,W);if(String(A)!==String(B))throw Error("local/global mismatch");
 checks++;yes+=A[0];
}
const xor=(p,q)=>p.flatMap(a=>q.map(b=>a^b));const pair=j=>[bit[j]^bit[j+64],bit[j+32]^bit[j+96]];
const e=j=>xor(pair(j),pair(j+16));
const sets=[new Set(),new Set(),new Set()];const add=(k,x)=>sets[k].add(x);
for(let j=0;j<32;j++)add(0,pair(j)[0]^pair(j)[1]);
for(let r=0;r<4;r++)for(let k=0;k<2;k++)for(const v of xor(e(r+4*k),e(r+4*k+8)))add(1,v);
const masks=r=>[0,8].flatMap(a=>[4,12].flatMap(b=>xor(e(r+a),e(r+b))));
for(let r=0;r<4;r++)for(let s=r+1;s<4;s++)for(const v of xor(masks(r),masks(s)))add(2,v);
let verified=0;
for(const group of sets)for(const s of group){
 const a=local(s,0n);if(!a[0]||a[1]!==1)throw Error("not minimal rank one");
 const b=local(s,s&-s);if(b[0]||b[1]!==1)throw Error("not a check");
 verified++;
}
const compatible=p=>{
 const Q=1-p**4/2,T=2*p*p-1.5*p**4,V=T*T,U=Q*Q-V;
 const W0=U*U,W1=2*U*V+V*V/2;
 const B=W1*W1,A=(W0+W1)**2-B;
 return (2*(A+B/2)**4-A**4);
};
console.log({checks,yes,verified,counts:sets.map(s=>s.size),iidHalf:compatible(0.5),iidFull:compatible(1)});

```
