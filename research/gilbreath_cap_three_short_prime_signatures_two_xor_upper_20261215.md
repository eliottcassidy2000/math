# Two fixed XOR reads suffice for short cap-three prime-wheel signatures

[Littlewood's four actual prime histories](https://github.com/eliottcassidy2000/math/blob/4b76f147f55b2895e60d44c8e5a2b4f6ca375595/research/gilbreath_cap_three_nonlinear_four_actual_prime_histories.md) prove that one fixed XOR can fail. Here is a matching worst-case two-read upper bound in a specified short range, with no cutoff on the starting prime.

Use n raw half-gaps (n+1 odd prime labels), the complete centered signature from depth two through the apex, every depth-two centered mask within {0,1,2,3}, and terminal mask one of {0,2}, {1,3}, {0,2,4}. For **3≤n≤10**, at most two fixed XOR probes of the depth-two high bits distinguish every possible apex on windows of actual consecutive primes **starting above 11** with that signature. The two probes may depend on the signature but not on their replies. This is not a theorem for larger n, for wider terminal masks, for an unknown depth-two cap, or for faults.

## Proof by an exhaustive normalized-word sieve

In each terminal mask the step is 2, hence the centered gcd is 1. The raw span is at most 5 because a larger span would add another term to the final progression. Translation of the half-gap word changes neither the heights after the first fold nor any centered positive-depth mask. Thus enumerate normalized words in {0,...,5}, minimum zero. Independent seed states are not admissible unless an actual raw lift is present. Reject a word if some small prime p can never be avoided by the prime-label offsets under any translate of the gaps or starting residue. For each p the test loops over shifts and asks if the cumulative sums miss some residue; the omitted factor 2 is a unit for odd p. Actual primes above 11 cannot fail any tested wheel, since none is itself a zero residue modulo the wheels used. Translation offsets for separate p can be chosen together by CRT, but the upper bound only uses necessity, not conjectural prime realizability.

For a signature, let D be the binary XORs of two high-bit words with opposite apex values. A bank separates the apexes exactly when every d in D has nonzero inner product with some query. For one read this asks for a linear functional taking 1 on D. For two fixed reads, try the first query a and solve the same linear equations on d with a·d=0. For two adaptive reads the second equations can differ by branch: use only pairs whose first answer is the corresponding branch bit. Equations on the empty difference set always pass. The replay checks these tests without assuming the candidate set is affine.

| Raw half-gaps | 0 reads (constant) | 1 fixed | 2 fixed | More than 2 |
|---:|---:|---:|---:|---:|
| 3 | 0 | 2 | 0 | 0 |
| 4 | 24 | 8 | 0 | 0 |
| 5 | 206 | 25 | 2 | 0 |
| 6 | 1247 | 66 | 2 | 0 |
| 7 | 5602 | 138 | 6 | 0 |
| 8 | 22178 | 269 | 6 | 0 |
| 9 | 79863 | 407 | 10 | 0 |
| 10 | 281548 | 531 | 8 | 0 |

The counts are for surviving wheel signatures; some may have no actual prime realization or fewer distinct actual states. They are not counts of prime windows. In the raw-lift census before the wheels, two n=7 signatures need three fixed reads but only two adaptive reads; six n=8 signatures require at least three adaptive reads. Modulo 3 alone removes all those higher-cost examples through n=8. Modulo 5 and 7 alone leave their higher costs unchanged through n=8.

**Explicit raw separation.** One n=7 raw signature has high-bit words 16,0,1,9,24,8 (read as binary integers) with respective apex labels 0,0,2,2,2,0. Its cross differences are all seven nonzero vectors on the three-dimensional subspace spanned by masks 1,8,16. Two fixed forms have a nonzero kernel on that subspace. Three coordinate probes suffice; adaptive read mask 8 first, then mask 1 if the reply is 0 or mask 17 if it is 1. In one n=8 signature, the unique high state has word 54 and height 3; the other shown states 34,2,22,32,0,52,20,4,16 have height 1. The differences from 54 include the seven nonzero vectors spanned by 34,2,20, so on the high-state branch any two queries leave some low state; masks 2,4,32 give a fixed three-read upper bound. Both are raw-lift obstructions, not assertions about actual prime windows. This is a separation of admissible inputs before and after arithmetic restrictions, just as a full tournament seam can retain more information than a restricted reading schedule; no equivalence between the two models is used.

## Sharper bound: modulo 3 alone, and only contiguous probes

Repeating the sieve using only the mod-3 wheel and requiring each query to be the XOR of a contiguous interval gives the same worst-case upper bound of two all the way through n=10. The corresponding counts (constant, one interval, two intervals) are (0,2,0), (24,8,0), (206,25,2), (1247,66,2), (5602,138,6), (22265,269,6), (81372,405,12), (297713,533,8). Consequently one can relax the prime start from above 11 to above 3 for this two-read upper bound. The four real states at n=5 from Littlewood prove sharpness even for unrestricted XORs.

At n=9 there is a real difference between the permitted queries **over the wheel model**. One of the two reflected signatures has high-bit words 40,76,44,24, with apexes 0,0,2,2. Its cross differences are 4,48,96,84. One unrestricted XOR works (mask 36, using the third and sixth depth-two sites), while no single interval does. In zero-based coordinates, a separator must contain bit 2; bits 4 and 6 agree and bit 5 is their opposite. If bit 5 is selected, a contiguous mask containing bit 2 would include bit 4, which is forbidden. If bits 4 and 6 are selected, such a mask would include the forbidden bit 5. Two singleton reads implement mask 36. Both reflected cases survive all relevant wheels, so Dickson plus the usual composite-hole construction would give an actual separation. Unconditionally a sieve below 25 million found one realization, with word 44, on consecutive primes 72,889–72,953. That is not enough to establish an actual interval-versus-arbitrary separation.

## Replay

The separate Gaussian elimination check agreed with an explicit query/branch brute force on 1,250 partial tables. The enumeration below certifies the finite upper bound. It enumerates words, not primes.

```js

const pc=x=>{let a=0;while(x){x&=x-1;a^=1}return a};
function centered(z,t,i){let a=z[i],g=0,b=0,lo=a,hi=a;const gcd=(x,y)=>y?gcd(y,x%y):x;for(let j=0;j<=t;j++){let v=z[i+j];if(v<lo)lo=v;if(v>hi)hi=v;g=gcd(g,Math.abs(v-a));if((j&t)===j)b^=v;}
 if(!g)return 1;let r=0;for(let x=(b&(g&-g))?g:0;x<=hi-lo;x+=2*g){if(x>5)return 64;r|=1<<x;}return r;
}
function sig(z){const n=z.length,f=centered(z,n-1,0);if(f!==5&&f!==10&&f!==21)return "";
 let k="";for(let h=2;h<n;h++)for(let i=0;i<n-h;i++){const m=centered(z,h,i);if(m===64||(h===2&&m>15))return "";k+=String.fromCharCode(32+m);}
 return k;
}
function value(z){let a=z,t=0,x=0;while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));if(++t===2)for(let i=0;i<a.length;i++)x|=(a[i]>>1)<<i;}return [x,a[0]];}
function wheel(z,p){for(let a=0;a<p;a++){let x=0,mask=1;for(const d of z){x=(x+a+d)%p;mask|=1<<x;}if(mask!==(1<<p)-1)return true;}return false;}
function fit(D,n){const B=Array(n).fill(0);for(const d of D){let r=d|(1<<n);for(let i=n-1;i>=0;i--)if(r&(1<<i)){if(B[i])r^=B[i];else {B[i]=r;r=0;break;}}if(r)return false;}return true;}
function prices(m,n){
 const A=[...m];if(new Set(m.values()).size<2)return [0,0];
 let D=new Set;for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][1]!==A[j][1])D.add(A[i][0]^A[j][0]);
 if(fit(D,n))return [1,1];
 let adapt=false;
 for(let a=1;a<1<<n;a++){
  const U=[...D].filter(d=>!pc(a&d));if(fit(U,n))return [2,2];
  if(adapt)continue;
  const S=[new Set,new Set];
  for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][1]!==A[j][1]&&!pc((A[i][0]^A[j][0])&a))S[pc(a&A[i][0])].add(A[i][0]^A[j][0]);
  if(S.every(x=>fit(x,n)))adapt=true;
 }
 return [3,adapt?2:3];
}
function catalogue(n){const G=new Map,z=Array(n).fill(0);
 function add(m,b,y){if(m.has(b)&&m.get(b)!==y)throw Error("signature");m.set(b,y);}
 function walk(j,hasZero){
  if(j<n){for(let v=0;v<=5;v++){z[j]=v;walk(j+1,hasZero||v===0);}return;}
  if(!hasZero)return; const k=sig(z);if(!k)return;let g=G.get(k);if(!g){g={raw:new Map,wheel:new Map,actual:new Map,witness:{},prime:{}};G.set(k,g);}
  const [b,y]=value(z);add(g.raw,b,y);if([3,5,7].every(p=>wheel(z,p))){add(g.wheel,b,y);g.witness[b]??=z.slice();}
 }
 walk(0,false);return G;
}

function wheelOnly(n,suite){
 const G=new Map(),z=Array(n).fill(0);let leaves=0;
 function rec(j,ze){
  if(j<n){for(let x=0;x<=5;x++){z[j]=x;if(j>=2&&centered(z,2,j-2)>15)continue;rec(j+1,ze||x===0);}return;}
  if(!ze)return;
  leaves++;if(!suite.filter(p=>p<=n+1).every(p=>wheel(z,p)))return;
  const k=sig(z);if(!k)return;let g=G.get(k);if(!g){g={m:new Map,w:{}};G.set(k,g);}
  const [b,v]=value(z);if(g.m.has(b)&&g.m.get(b)!==v)throw Error("signature");g.m.set(b,v);
  g.w[b]??=z.slice();
 }rec(0,false);return {G,leaves};}
function intervalCost(m,n){
 const P=Array.from({length:n},(_,i)=>Array.from({length:n-i},(_,j)=>((1<<(i+j+1))-1)^((1<<i)-1))).flat();
 const D=new Set,A=[...m];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][1]!==A[j][1])D.add(A[i][0]^A[j][0]);if(!D.size)return 0;
 const fit=(Q,R)=>[...R].every(d=>pc(Q&d));
 if(P.some(q=>fit(q,D)))return 1;
 return P.some(q=>P.some(r=>fit(r,[...D].filter(d=>!pc(q&d)))))?2:3;
}

const table=[];
for(let n=3;n<=10;n++){
 const {G}=wheelOnly(n,[3,5,7,11]),stats={};
 for(const {m} of G.values()){
   const [f,a]=prices(m,n-2);if(f>2||a>2)throw Error("wheel obstruction");
   stats[f]=(stats[f]??0)+1;
 }
 table.push([n,stats[0]??0,stats[1]??0,stats[2]??0]);
}
const expected=[[3,0,2,0],[4,24,8,0],[5,206,25,2],[6,1247,66,2],[7,5602,138,6],[8,22178,269,6],[9,79863,407,10],[10,281548,531,8]];
if(JSON.stringify(table)!==JSON.stringify(expected))throw Error("count mismatch");
const interval=[];
for(let n=3;n<=10;n++){
const {G}=wheelOnly(n,[3]),z=[0,0,0];
for(const {m} of G.values()){const c=intervalCost(m,n-2);if(c>2)throw Error("interval obstruction");z[c]++;}
interval.push(z);
}
if(JSON.stringify(interval)!==JSON.stringify([[0,2,0],[24,8,0],[206,25,2],[1247,66,2],[5602,138,6],[22265,269,6],[81372,405,12],[297713,533,8]]))throw Error("interval counts");
console.log({table,interval});
```
