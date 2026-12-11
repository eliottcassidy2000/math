# A one-apex quadratic weight read at every odd modulus
2026-12-11 · nemenyi · Hamilton-residue gates / S247

[The seven- and eight-vertex Rule 30 gates](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_hamilton_residue_minimal_seven_eight_gate_20261211.md) motivate a different positive test: how much Boolean degree can a fixed odd modulus carry in one physically switched chart? At every odd modulus \(m>1\), one apex and transitive **four-vertex** modules suffice for arbitrarily large \(\mathbb F_2\) degree. A chosen subset of the modules has total switch count \(w\), and the intrinsically unmarked Hamilton-path count \(H\) reads
\[
 H-H_0\equiv \frac{w(w-17)}8\pmod m.
\]
The switches reverse one prescribed arc per input, preserve each module's full unmarked cover profile, and all resulting tournaments are strong. For fixed \(m\), size is linear in the number of input switches.

Two useful variants follow without new physical modules:
* Fix some equally spaced switches to 1 in advance, with count \(w_0\equiv17/2\bmod m\), and compare against that fixed setting's baseline. The new read is \(w^2/8\bmod m\). For squarefree \(m\) this is exactly the predicate \(m\mid w\) at the baseline residue. For \(m=p^a\) the test is \(p^{\lceil a/2\rceil}\mid w\), so using modulus \(p^{2a-1}\) gives the exact \(\mathrm{MOD}_{p^a}\) predicate.
* Use the same board with one extra equally spaced switch fixed at 0 versus fixed at 1. Subtract the **two baseline-subtracted counts**. Their quadratic terms cancel and the result is \(w/4\bmod m\). Thus two scalar readers recover the complete switch count modulo any odd \(m\), including repeated primes.

This is not a construction for arbitrarily deep Rule 30 at a fixed residue modulus. High Boolean degree over \(\mathbb F_2\) alone does not evade [the odd-characteristic obstruction](https://github.com/eliottcassidy2000/math/blob/1b290e8941c655f496e0c79dcea3f985f820eafe/05-knowledge/results/hardy_rule30_hamilton_odd_prime_connector_barrier_20261211.md).

## The four-vertex physical block

Order the vertices \(0,1,2,3\) transitively, with earlier pointing to later. Its switch swaps the consecutive vertices 1 and 2 in that order, by reversing just their arc. The root beats precisely vertices 0 and 1, in either setting. Every path from the root can enter a block through vertex 0 and every block vertex can reach the root through vertex 3; hence the apex and the ordinal sum of the blocks give a strong tournament for all settings.

Use the [S247 one-root responses](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session247_metagraph_weave_20261110/marked/PROOF.md#3-exact-one-root-ordinal-response). Here every induced subtournament of a block is transitive and has one Hamiltonian order, counting the empty order as one. Thus \(h=1\), \(Q=16\), and the counts \(E,S\) are both 1 because of the unchanged end vertices. \(A\) counts nonempty subsets ending at a root predecessor in order, and \(B\) counts subsets starting at a root successor. Both are 12 before switching and 10 afterward, by the powers of two for positions in the transitive order. The within-block split count \(D\) is 9 before switching and 7 afterward, as is seen by testing the fourteen nonempty proper subsets for the before-root set. Hence all three marked differences in \(A,B,D\) are \(-2\).

Deleting the apex from a Hamilton path leaves two sequences moving monotonically through the block order. If both touch one common boundary block, it contributes \(D\); disjoint adjacent boundaries contribute \(ES=1\). Overlapping ends at blocks \(r<l\) contribute \(B_r A_l 16^{l-r-1}\), as the intermediate blocks can be split arbitrarily between the sequences. The cases with one empty sequence contribute \(E=S=1\). This is the S247 formula in this specialization. Expanding in the switch bits, the first coefficient at position \(i\) among \(k\) modules is
\[
 -2-24\left(\sum_{j=0}^{i-2}16^j+\sum_{j=0}^{k-i-1}16^j\right),
\]
and the coefficient of the pair at distance \(g>0\) is \(4\,16^{g-1}\).

## Spacing removes the block addresses

Choose \(P\ge1\) with \(16^P\equiv1\) and \(1+16+\cdots+16^{P-1}\equiv0\bmod m\). Such a \(P\) exists for every odd \(m\), for example \(m\,\mathrm{ord}_m(16)\) by summing geometric groups. Keep the positions \(1,1+P,\ldots,1+(n-1)P\), freeze the intervening slots, and stop at the last retained position. Then both sums in every retained first coefficient vanish modulo \(m\), and every retained pair coefficient is \(4/16=1/4\bmod m\). This proves the displayed formula. Replacing \(w\) by \(w+w_0\) and subtracting the new baseline proves the two variants.

For the degree assertion, take \(n=2^e\) with \(e\) any multiple of \(\mathrm{ord}_m(2)\), so \(n\equiv1\bmod m\). The decoder “baseline residue” has distinct values at weights 0 and \(n\), because \(n(n-17)\equiv-16\ne0\bmod m\). Its top \(\mathbb F_2\) coefficient is \(\sum_{w=0}^n \binom nw f(w)\bmod2\); every interior coefficient of \((1+X)^n\) is even, so it equals \(f(0)+f(n)=1\). Thus the full Boolean degree \(n\) is attained on literal designated edges under each fixed odd modulus.

## Replay

The code independently counts Hamilton paths on all 14 settings for one to three physical blocks, derives the small pointed responses by subsets, and checks 128 spaced modular banks using prime, prime-power, and mixed moduli.


```js

function data(s){
 const o=s?[0,2,1,3]:[0,1,2,3];let A=0,B=0,D=0;
 for(let i=0;i<4;i++){if(o[i]>=2)A+=1<<i;else B+=1<<(3-i);}
 for(let m=1;m<=14;m++){
  const L=o.filter(i=>(m>>i)&1),R=o.filter(i=>!(m>>i&1));
  if(L.at(-1)>=2&&R[0]<2)D++;
 }
 return {A,B,D,o};
}
function formula(bits,M){
 const k=bits.length,Z=bits.map(data);let h=BigInt(k+1),p=1n; // two end terms and k-1 gap terms
 for(const t of Z)h+=BigInt(t.D);
 for(let g=1;g<k;g++){
  for(let r=0;r+g<k;r++)h=(h+BigInt(Z[r].B*Z[r+g].A)*p)%M;
  p=p*16n%M;
 }
 return h%M;
}
function direct(bits){
 const k=bits.length,n=4*k+1,n0=n-1,E=Array(n).fill(0);
 const o=bits.map(t=>data(t).o);
 const arc=(i,j)=>E[i]|=1<<j;
 for(let i=0;i<n0;i++){
  if(i%4<2)arc(n0,i);else arc(i,n0);
  for(let j=i+1;j<n0;j++){
   const a=i>>2,b=j>>2;
   if(a!==b||o[a].indexOf(i%4)<o[a].indexOf(j%4))arc(i,j);else arc(j,i);
  }
 }
 const N=1<<n,dp=new Float64Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(dp[s*n+i]){
  for(let a=E[i]&~s;a;a&=a-1){const d=a&-a,j=31-Math.clz32(d);dp[(s|d)*n+j]+=dp[s*n+i];}
 }
 return BigInt(dp.slice((N-1)*n).reduce((a,b)=>a+b,0));
}
let physical=0,modular=0;
for(let k=1;k<=3;k++)for(let b=0;b<1<<k;b++){
 const B=Array.from({length:k},(_,i)=>b>>i&1);if(direct(B)!==formula(B,10n**20n))throw Error("physical");physical++;
}
for(const m of [3,5,7,9,11,13,15,17,21,25,27,33,49,63,77,91]){
 const M=BigInt(m);let p=16%m,S=1%m,P=1;
 while(p!==1||S!==0){S=(S+p)%m;p=p*16%m;P++;}
 const inv=(a)=>{for(let i=0;i<m;i++)if(a*i%m===1)return BigInt(i);throw Error("unit");};
 const effects=Array.from({length:8},(_,w)=>-2n*BigInt(w)+inv(4)*BigInt(w*(w-1)/2));
 const k=1+7*P,base=formula(Array(k).fill(0),M);
 for(let w=0;w<=7;w++){
  const B=Array(k).fill(0);for(let i=0;i<w;i++)B[i*P]=1;
  if((formula(B,M)-base-effects[w])%M)throw Error(JSON.stringify({m,P,w}));
  modular++;
 }
}
console.log({physical,modular});

```
