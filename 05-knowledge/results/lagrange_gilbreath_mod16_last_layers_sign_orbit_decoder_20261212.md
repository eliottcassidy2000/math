# The last mod-16 Gilbreath layers reduce to two sign orbits

The [free-sign mod-8 barrier](https://github.com/eliottcassidy2000/math/commit/10a7544e4c0b31436b040ac0fe42cf9add1c69ff) says the next residue bit usually buys nothing if signs are discarded. Here is a linear-time exact tail test one bit higher. Work modulo 8 on the normalized values, corresponding to original residues modulo 16. Assume the low-bit recurrence first vanishes at order j and ask for zero modulo 8 at that same terminal order. The low bits two rows earlier alternate, because their difference is the all-one word. We take the incoming tail row only up to independent signs, as in the free-sign relaxation.

## Two layers: only even residues 0 and 4 can force a disagreement

On an alternating row, the signed odd entries come from the orbits {±1},{±3}; the even entries come from {0},{4},{±2}. Before taking the next difference, we may independently choose a representative of each orbit. The final row can be zero iff the preceding odd differences can all be chosen equal, i.e. all have the same orbit {±k}, with k=1 or 3.

An odd neighbor of an even 0 forces k to be its own odd class. An odd neighbor of an even 4 forces k to be the *other* odd class. A flexible even entry {±2} never creates an obstruction. Indeed, take every odd entry to be its positive representative 1 or 3. If the desired difference class is 1, take every flexible even entry to be 2; if it is 3, take them all to be 6. Both choices work for either odd class. Thus these are the only constraints and they reduce to comparing one-bit labels at adjacent pairs. The proof works on a path or an even cycle.

The test is sharp even when the incoming alternating row itself is not known with signs. Without the freedom to choose those signs the same local condition remains necessary, but the flexible even rule alone need not suffice.

## Three layers: a four-state transfer matrix

Take instead the row one stage earlier, given as orbits of numbers a_i. Its differences have alternating low bits regardless of the chosen signs. For a fixed target k, choose signs s_i for a_i and set

    b_i = s_(i+1) a_(i+1) − s_i a_i  (mod 8).

A sign assignment is feasible exactly when each adjacent pair b_i,b_(i+1) passes the two-layer comparison above. Each comparison depends on three consecutive signs only. Keep the last two signs as a four-state Boolean transfer, append one sign, and drop the first. On a cycle, fix the initial two signs and close the last two windows with those same signs; on a strip omit the wraparound constraints. Test both k=1 and k=3. This is O(N) work, and backtracking supplies actual sign choices. It is an exact local test for a fixed incoming orbit row, not a search over all ways to reach that row.

## A controlled noise calculation

To relate this to the [biased phase-read discussion](https://github.com/eliottcassidy2000/math/commit/1256bc3c9d7b49b5c7f5d781debc505c154b70a7), consider an artificial alternating cycle of 2m slots whose residues are independent and uniform in each parity. For a fixed target k, an even entry between two odd entries is compatible with probability 3/4 if their classes agree and 1/2 if they differ. Multiply by the 1/2 weight for each odd class and take the trace of the 2×2 transfer to close the cycle. The eigenvalues are 5/8 and 1/8. Both targets can pass simultaneously exactly when all even entries are flexible, with probability 2^(-m). Therefore the exact probability that either target passes is

    2[(5/8)^m + (1/8)^m] − (1/2)^m.

At 128 slots that is about 1.73×10^−13. This quantifies the difference from the coarser free-sign screen under a specified input law only. Actual tail rows need not be uniform or independent. If the terminal order is later than the first low-bit vanishing order, reaching zero at that first order is sufficient but may no longer be necessary.

## Replay

The code exhausts 1,554 alternating orbit rows against explicit sign choices and compares the three-layer transfer to direct sign enumeration on 1,024 eligible four-slot inputs. It also checks the artificial noise formula by exact weighted enumeration to eight slots.

```js
const signs=x=>[x,(-x)&7];
const T=x=>x.map((v,i)=>(x[(i+1)%x.length]-v)&7);
const abs8=x=>Math.min(x,8-x);
function edge(a,b,k){
 const [o,e]=a&1?[a,b]:[b,a];
 if(!(o&1)||(e&1))throw Error('parity');
 return (e&2)!==0||abs8((o-e)&7)===k;
}
function two(a){return [1,3].some(k=>a.every((x,i)=>edge(x,a[(i+1)%a.length],k)));}
function everySign(a,f){
 const b=Array(a.length);
 function rec(i){if(i===a.length)return f(b);for(const z of new Set(signs(a[i]))){b[i]=z;if(rec(i+1))return true;}return false;}
 return rec(0);
}
function three(a){
 const n=a.length;
 for(const k of [1,3])for(let s=0;s<2;s++)for(let t=0;t<2;t++){
  let Q=[[s,t]];
  for(let i=2;i<=n+1;i++){
   const U=[];
   for(const [u,v] of Q)for(const w of i<n?[0,1]:[i===n?s:t]){
    const x=signs(a[(i-2)%n])[u],y=signs(a[(i-1)%n])[v],z=signs(a[i%n])[w];
    if(edge((y-x)&7,(z-y)&7,k)&&!U.some(([j,l])=>j===v&&l===w))U.push([v,w]);
   }
   Q=U;
  }
  if(Q.length)return true;
 }
 return false;
}
let tests2=0,tests3=0;
for(let m=1;m<=4;m++){
 let sum=0;
 for(let h=0;h<6**m;h++){
  let j=h,a=[],p=1;
  for(let i=0;i<m;i++,j=Math.floor(j/6)){
   const e=2*(j%3),o=1+2*(Math.floor(j/3)%2);
   a.push(e,o);p*=e===2?4:2;
  }
  const exact=everySign(a,b=>{const d=T(b).map(abs8);return d.every(v=>v===d[0]);});
  if(exact!==two(a))throw Error(['two',a]);
  sum+=exact?p:0;tests2++;
 }
 if(sum!==2*(10**m+2**m)-8**m)throw Error(['mass',m,sum]);
}
for(let j=0;j<4096;j++){
 const a=Array.from({length:4},(_,i)=>(j>>(3*i))&7),w=T(a).map(x=>x&1);
 if(!w.every((x,i)=>x!==w[(i+1)%4]))continue;
 if(three(a)!==everySign(a,b=>two(T(b))))throw Error(['three',a]);
 tests3++;
}
console.log({tests2,tests3,halfLength64:2*((5/8)**64+(1/8)**64)-(1/2)**64});
```
