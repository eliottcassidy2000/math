# Fourteen is the sharp joint 3/23 readout length for the odd fixed-graft starts

**Status:** exact, using the fixed S225 graft and its certified local lifts. Sharpens the [36-step certificate with at most two odd steps](hardy_collatz_graft_readout_23_phase_20261210.md); the 14-step certificate permits up to six odd steps.

Let h_j be the Hamilton-path count on the fixed transitive-triple graft family. Among its odd starts, the least number H of shortcut Collatz steps for which every pair of a unit modulo 3^E and an arbitrary residue modulo 23^F occurs infinitely often, for all E,F≥1, is **14**.

## Finite comparison over all depths

Take the joint phase period 3432 for residues modulo 9 and 23. The replay verifies K^3432=I modulo 207. As before, record for each j mod 8 the pairs (h_j mod9,h_j mod23). Record both the full table and the subset where the local scalar derivatives at 3 and 23 are units. The dyadic word fixes just the required time phase mod8 for this table, by the [local graft lemma](chan_pak_single_graft_odd_prime_clock_obstructions_20261210.md).

For an odd-start word of length H with s odd steps and affine numerator B, one phase pair (v,z) covers the scaled output box

    2^H y_3 ≡ B+3^s v (mod 3^(s+2)),
    2^H y_23 ≡ B+3^s z (mod 23).

For a full-table pair this is a **necessary** box for an actual trajectory from that phase; its higher digits might fail to lift. For a regular-table pair these two conditions are **sufficient** for arbitrary compatible refinements in both output coordinates: the same time-modulus CRT and regular local lifts as in the 36-step result apply. The dyadic transient in the first-four-bit phase test is finite and therefore does not affect whether a class occurs infinitely often.

The trie below takes the union of boxes, with one 23-bit mask at each ternary cylinder. Along any ternary branch take the OR of all ancestor masks. If it becomes the full mask, the whole remaining branch is covered. A branch at depth H+2 with a missing bit gives an explicit residue pair outside the union. This keeps exactly the shared finite precision, without screening off outcomes just because one word's box fails.

H=1 through 5 already fail by the [sharp six-step triadic obstruction](hardy_collatz_six_step_triadic_coverage_20261210.md); At H=0 the full phase table misses the raw pair (7 mod9, 6 mod23), even without a dyadic constraint, and the replay checks this separately. For H=6 through 13 the full table leaves a missing box at each length. At H=14 the regular table already covers everything using words with s≤6. Thus there is no reliance on unknown behavior of singular local branches for the upper or positive-length lower bounds.

## Replay

```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],I=K.map((r,i)=>r.map((_,j)=>+(i===j))),X=[[1],[0],[4],[1]];
const mod=(x,p)=>(x%p+p)%p;
const mul=(A,B,p)=>A.map(r=>B[0].map((_,j)=>mod(r.reduce((s,x,i)=>s+x*B[i][j],0),p)));
function pow(k,p){let A=K,B=I;while(k){if(k%2)B=mul(A,B,p);A=mul(A,A,p);k>>=1;}return B;}
const form=(period,p)=>pow(period,p*p)[0].map((x,i)=>(x-I[0][i])/p);
const f3=form(26,3), f23=form(264,23),M=9*23;
if(JSON.stringify(pow(3432,M))!==JSON.stringify(I))throw Error("joint period");
const digest=x=>x.reduce((s,n,i)=>s+n*V[i][0],0);
const raw=Array.from({length:8},()=>new Set()),reg=Array.from({length:8},()=>new Set());
let V=X;
for(let j=0;j<3432;j++){
 const v=(V[0][0]%9)*23+V[0][0]%23;
 raw[j%8].add(v);
 if(mod(digest(f3),3)&&mod(digest(f23),23))reg[j%8].add(v);
 V=mul(K,V,M);
}
if(raw.some(S=>S.has(7*23+6)))throw Error('zero-step obstruction failed');
const phase=new Map();
[1,11,5,7,9,3,13,15].forEach((a,i)=>{let w=0;for(let j=0;j<4;j++){if(a%2){w|=1<<j;a=(3*a+1)/2;}else a/=2;}phase.set(w,i);});
function coverage(h,bank,maxOdd){
 const MAX=(1<<23)-1, tree=Array.from({length:h+3},()=>new Map());
 for(let w=1;w<2**h;w+=2){
  let B=0,s=0;for(let i=0;i<h;i++)if(w&(1<<i)){B=3*B+2**i;s++;}
  if(s>maxOdd)continue;
  const m=3**(s+2),ph=phase.get(w&15);
  for(const pair of bank[ph]){
   const a=(3**s*Math.floor(pair/23)+B)%m,b=(3**s*(pair%23)+B)%23;
   tree[s+2].set(a,(tree[s+2].get(a)??0)|(1<<b));
  }
 }
 function walk(a,d,inherited){
  const now=inherited|(tree[d].get(a)??0);
  if(now===MAX)return null;
  if(d===h+2)return [a,Math.clz32((MAX^now)&-(MAX^now))^31];
  for(let t=0;t<3;t++){const fail=walk(a+t*3**d,d+1,now);if(fail)return fail;}
  return null;
 }
 return walk(1,1,0)??walk(2,1,0);
}
for(let h=6;h<14;h++){
 const witness=coverage(h,raw,h);if(!witness)throw Error("missing obstruction at "+h);
 console.log(h,witness);
}
if(coverage(14,reg,6)!==null)throw Error("14-step cover failed");
console.log("14 covered");
```
