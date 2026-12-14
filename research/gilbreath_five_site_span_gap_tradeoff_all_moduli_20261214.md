# Five-site fold collisions: exactly one conflict class

Continuation of the [all-modulus half-gap cap](https://github.com/eliottcassidy2000/math/commit/aeba7654654f5b2566338888957ebcd2ad0d5cc3) and of [the dyadic span proof and witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/2249a0b2d5695778f083c4ad01dcdffbfbea42ab/abstract-concepts/gilbreath-five-prime-collision-exact-diameter-and-gap-tradeoff.md). This uses that proof's signed-key enumeration, credited there to Weil. The older quartic packet and Moore-pentagon distinctions in the dyadic atlas remain pertinent: realizability is distinct from a residue equality or a packing count.

Let (Q\ge8) be divisible by four. A pair consists of positive four-half-gap rows with equal ordered prime-site residues modulo (2Q), penultimate rows in {0,2}², opposite apices and locally admissible five-site patterns. Let (S) denote their larger half-span (sum of the four half-gaps) and (H) their largest half-gap. Individual minima are
```
min S = 2Q+4 if Q=8 or 3 divides Q, and 2Q+8 otherwise.
min H = Q+2 if Q≡1 mod 3, and Q+1 otherwise.
```
They are attained simultaneously in every class except **Q≡32 mod 60**. In that class the lexicographic optima are
```
span first:    (S,H) = (2Q+8, Q+3)
half-gap first:(S,H) = (2Q+10,Q+1)
```
Physical span is twice half-span, so the tradeoff there costs four physical units. For example Q=32 is prime-site modulus 64, not 32. These are exact admissible-template optima, with necessary lower bounds for actual windows of five primes >5. Outside separately verified prime witnesses, no actual realization is asserted. Nothing here constrains the apex anchored at 3.

## Completeness and finite reduction

Let x,y,z be the signed adjacent changes of a four-half-gap row. At least one of the two penultimate flags switches (zero vs two). At its zero, the corresponding edge change x or z equals ±y. In the other row it still has that same signed relation modulo Q, but its absolute value differs by 2. Same signs would force Q to divide 2. Opposite signs therefore force 2y≡±2 modulo Q. For a fixed y, the only eligible endpoint magnitudes are |y|−2, |y|, |y|+2, with negative magnitudes ignored. Each sign is checked. Reconstruct the row from a starting half-gap a and shifts (0,x,x+y,x+y+z); the other start is a+kQ for integer k. The signed keys mod Q and kQ guarantee matching site offsets. At primes dividing 2Q, both tuples have identical offset sets mod that prime, so CRT gives compatible common start residue modulo 2Q. At other primes, their individual missed-class conditions are enough for this local optimization.

Restrict both sums to at most 2Q+10. The certificate gives a witness within that cap for both optimizations, so no pair beyond it can improve either optimum. Then |y|≤2Q+10, and |kQ|≤2Q+6 since each positive row has three other entries. For each signed pair and k, the smallest feasible a follows from positivity. Only its next 14 integer increments need be tested: mod 3/5 admissibility depends on a modulo 15, and another representative only increases span and height. The two-element mark distinguishing apex 0 from 2 uses the XOR of the two penultimate zero flags.

Put u=Q/2. For u≥256 the middle step must be of the form αu±1, |α|≤4, and |k|≤2. The endpoint changes have affine constants of magnitude ≤3, and the four offsets have bounds (0,3,4,7). The positivity threshold is the maximum of affine terms with constants of magnitude at most 8. Their order for u≥256 is fixed by slopes first, constants second. Each trial gap has constant bounded by 29, and each trial sum by 102 (four base terms bounded by 22 plus offset constants summing to at most 14). Thus all comparisons in the search, including sort order, feasibility, and comparisons against the reported optima, are fixed throughout this range: constant differences at most 204 cannot reverse a nonzero integer slope. Signed-residue matching is likewise fixed, since two affine steps agree modulo 2u only when their constants agree and their slopes agree modulo two. Residue admissibility only depends on u mod 15. Even u=256,258,…,284 suffice for the tail; the replay checks these representatives (use upper bound 284) and every earlier even u≥4.

## Exact replay
```js
function diam(m,cap=Infinity){
 const mod=(x,l)=>(x%l+l)%l; const lim=2*m+10, all=new Map();
 for(const y0 of [1,m/2-1,m/2+1,m-1])for(let y=y0+Math.ceil((-lim-y0)/m)*m;y<=lim;y+=m){
  const h=Math.abs(y);
  for(let dl of [-2,0,2])for(let dr of [-2,0,2])for(let sx of [-1,1])for(let sz of [-1,1]){
   if(h+dl<0||h+dr<0)continue;
   const x=sx*(h+dl), z=sz*(h+dr),r=[0,x,x+y,x+y+z],s=r.reduce((a,b)=>a+b,0), low=1-Math.min(...r);
   if(4*low+s>lim)continue;
   const key=[x,y,z].map(v=>mod(v,m)).join(",");let v=all.get(key);if(!v)all.set(key,v=[[],[]]);v[Number((dl===0)!==(dr===0))].push({r,s,low});
  }
 }
 const okay=a=>[3,5].every(p=>{let S=0,B=1;for(const x of a){S=mod(S+x,p);B|=1<<S;}return B!==2**p-1});
 let best=lim+1,cases=[];
 for(const [key,[L,R]] of all)for(const u of L)for(const v of R)for(let k=-Math.floor((lim-4)/m);k<=Math.floor((lim-4)/m);k++){
  const D=k*m,min=Math.max(u.low,v.low-D);
  for(let i=0;i<15;i++){
   const a=min+i,S=Math.max(4*a+u.s,4*(a+D)+v.s);if(S>best)break;
   const A=u.r.map(x=>x+a),B=v.r.map(x=>x+a+D);
   if(!okay(A)||!okay(B)||Math.max(...A,...B)>cap)continue;
   if(S<best){best=S;cases=[];}cases.push({A,B,key});break;
  }
 }
 return [m,best,cases.length,cases];
}

for(let u=4;u<=284;u+=2){
 const q=2*u, [,S,,rows]=diam(q);
 const H=Math.min(...rows.map(({A,B})=>Math.max(...A,...B)));
 const h=q+(q%3===1?2:1), [,T,,capRows]=diam(q,h);
 const delta=q===8||q%3===0?4:8, conflict=q%60===32;
 const want=[delta,conflict?3:h-q,conflict?10:delta];
 if(!rows.length || !capRows.length || String([S-2*q,H-q,T-2*q])!==String(want))throw [q,S,H,T,want];
}
```
