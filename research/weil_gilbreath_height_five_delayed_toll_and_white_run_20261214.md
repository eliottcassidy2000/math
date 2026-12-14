# A height-five seed can pay late and stay orange through arbitrarily long white runs on every wheel

The [height-five reduction](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) leaves two initial tolls of 1, a zero-toll bridge at height 3, then one forced 1 and a white run (height 2 if it remains orange). [Riemann's ramps](https://github.com/eliottcassidy2000/math/blob/46faf8508f8f85ad0c09a4b93f861b18cbf825c7/research/gilbreath_height_five_three_all_prime_ramp_bridges_20261214.md) admit the bridge on every wheel. The following admits the entire toll sequence, with an arbitrarily long white run after the last charge, away from the fixed prime-3 wall.

## The skipped integer sets both the transfer time and the white length

Choose J≥4 and omit J from the unit staircase after an initial 5:

    5,1,2,…,J−1,J+1,J+2,…

At row one, the leftmost entry is 4, all other entries are 1 except one 2 at position J−1 (positions start at 0). Row two starts with 3; the remaining cells are binary with exactly two 1s, at positions J−2 and J−1. All later rows off the left boundary are binary and follow XOR. This is the marked pulse construction of the [dyadic rib chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md), but the two adjacent pulses here come from a single omitted integer in a quadratic prime-offset construction.

Modulo two, the left boundary t steps after row two is

    1 + binom(t,J−2) + binom(t,J−1) = 1 + binom(t+1,J−1).

The first white bit occurs at t=J−2. The consecutive white interval has length exactly 2^v₂(J−1): Lucas says all bits of J−1 must occur in t+1, and the first bit required is at v₂(J−1). The left height is 3 until the first white, since no sibling can yet see the pulses. At first white the binary sibling must be 1 and left height drops to 2; subsequent siblings are zero exactly as long as the white run lasts. It then drops to 1. Thus the originally marked 5 pays the exact tolls 1,1, then zeros, one delayed 1, then zeros for the rest of the white run. The modulus calculation is exact on the entire infinite model, not merely a check at dyadic times.

## Every prime wheel allows it

Let Q(j)=10+j(j+1). The prime offsets belong to {0} ∪ Q(Z) ∪ (Q(Z)−2J): after including j ramp gaps, the offset is Q(j) for j<J and Q(j+1)−2J for j≥J. Require 105|J. At 2 all offsets are even. At 3,5,7 the two quadratics have identical images. At 3 the image contains 0 and misses one residue. At 5 and 7, a quadratic image plus one extra point still cannot fill the field.

For an odd prime q≥11, completing the square turns the two quadratic images into translates of the squares by centers separated by δ=2J. If δ=0 mod q they miss (q−1)/2 common residues. Otherwise the number of common missing residues is

    (q−3+χ(δ)+χ(−δ))/4,

where χ is the quadratic character. To derive it, multiply (1−χ(x)−[x=0])/2 by its translate and sum. The correlation Σχ(x)χ(x+δ)=−1 follows by completing the square and counting y²=z²−δ², equivalently (z−y)(z+y)=δ². The common missing count is at least two, so the additional offset 0 cannot close the wheel.

The conditions 105|J and v₂(J−1)=k are simultaneously solvable by CRT for any positive k. Hence both an arbitrarily delayed final toll and an arbitrarily long *subsequent even orange run* withstand all local obstructions. This is stronger than just permitting the zero bridge. Using Dickson and a separate CRT prime for each unwanted offset would realize any fixed finite prefix as consecutive primes, but it does not attach any such prefix to the actual wall. For the actual wall, [the anchored modulo-three blackout](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md) remains applicable. The [flat-strip characterization](https://github.com/eliottcassidy2000/math/blob/83b78b288ba5f492ceb19b14f71be3c4f42dc48f/research/gilbreath_rule90_constant_wall_runs_exact_strips_20261214.md) identifies the anchored equality that such an unanchored model evades.

## Finite endpoint variant and replay

Changing *only* the last gap of the finite ramp (5,1,2,…,j) to j±1 makes one terminal row-two pulse instead of a pair. The same proof reaches height 2 at depth j, with last toll 1. This finite version is admissible exactly when j≠1 mod 3 for + and j≡1 mod 3 for −, for j≥3: the unedited offsets are 0 and Q(0),…,Q(j−1), and only the last offset is Q(j)±2. At 5 the unedited quadratic image contains 0 so adding one cannot fill it; at primes ≥7 the quadratic image plus two points cannot fill it. Mod 3 gives the stated criterion. Consecutive prime examples include the + variant at depth 6, beginning 10,125,277, whose offsets are (0,10,12,16,22,30,40,54). The finite example does not certify arbitrary occurrence of the long-white-run construction.

```js
const F=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function verify(J,k){
 const run=2**k;let v=[5,...Array.from({length:J+run},(_,i)=>i+1+(i+1>=J))],row=[];
 for(let t=0;v.length;t++){row.push(v[0]);v=F(v);}
 if(row[0]!==5||row[1]!==4)throw Error("initial");
 for(let r=2;r<J;r++)if(row[r]!==3)throw Error(["bridge",J,r,row[r]]);
 for(let r=J;r<J+run;r++)if(row[r]!==2)throw Error(["white",J,r,row[r]]);
 if(row[J+run]!==1)throw Error(["end",J,row.at(-1)]);
}
function test(){
 const Js=[];
 for(let k=1;k<=6;k++){
  let J=105;while((J-1)%(2**(k+1))!==2**k)J+=105;
  verify(J,k);Js.push(J);
  for(let p=2;p<=101;p++){
   if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
   const S=new Set([0]);
   for(let x=0;x<p;x++){let q=10+x*(x+1);S.add(q%p);S.add(((q-2*J)%p+p)%p);}
   if(S.size===p)throw Error(["wheel",J,p]);
  }
 }
 return Js;
}

function check(j,e){
 const g=[5,...Array.from({length:j},(_,i)=>i+1+(i===j-1?e:0))];let v=g,pays=[];
 while(v.length>1){pays.push(v[1]);v=F(v);}
 if(String(pays)!==String([1,1,...Array(j-3).fill(0),1])||v[0]!==2)throw Error([g,v,pays]);
 const o=[0];for(const x of g)o.push(o.at(-1)+2*x);
 for(let p=2;p<=o.length;p++){if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
  if(new Set(o.map(x=>x%p)).size===p)return false;
 }
 return true;
}
function scan(N){
const s=new Uint8Array(N+1);for(let q=2;q*q<=N;q++)if(!s[q])for(let j=q*q;j<=N;j+=q)s[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!s[i])P.push(i);
const first={};for(let i=0;i+4<P.length;i++){
 if(P[i+1]!==P[i]+10)continue;
 for(let j=1;i+1+j<P.length;j++){
  const d=P[i+1+j]-(P[i]+10+j*(j+1));
  if(j>=3&&Math.abs(d)===2){first[j+','+(d/2)]??=P[i];break;}
  if(d!==0)break;
 }
}
return first;
}
if(String(test())!=="315,525,105,945,5985,2625")throw Error("white-run audit");
for(let j=3;j<110;j++)for(const e of [-1,1]){
 if(check(j,e)!==(e===1?j%3!==1:j%3===1))throw Error([j,e]);
}
if(scan(25000000)["6,1"]!==10125277)throw Error("prime check");
```
