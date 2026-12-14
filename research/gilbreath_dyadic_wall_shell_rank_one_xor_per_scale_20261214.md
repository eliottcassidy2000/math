# All dyadic wall outputs share one situated chart, with one XOR per active shell

Use the [one-bit Rule 90 lift](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md) and its [thickened Sierpiński stencil](https://github.com/eliottcassidy2000/math/blob/d47d5701bbe4904ac684638ca5ee17df21dc7f69/research/gilbreath_sparse_rule90_lift_chart_count_20261214.md). This extends them from a nominated time to linked dyadic samples, without rereading earlier comparisons or inventing independently chosen signs for each target.

Let y(t,i) be the row of absolute differences t steps from the original gap row. Request the apex at every N_s=2^s−1, s=1,…,S. Fix the *situated* low residues modulo H and know the original high-bit prefix XORs (or use the signed flat checksum for each prefix). A forward gate (t,i) has parity transport to sample s iff i is a submask of N_s−1−t. Since N_s−1−t is the s-bit complement of t+1, this is precisely

    i & (t+1) = 0 and (i | (t+1)) < 2^s.

Thus an eligible gate enters at its first-hit shell s=bitlength(i | (t+1)) and remains in every later sample. In particular the full lower sensor stencil for any earlier dyadic target is a subset of the largest sensor stencil (every transported gate, both its input cells and its output cell, are already in the latter). All original high-bit influences are exactly prefixes through index N_s. Their bit contribution increases by the XOR of the newly appended dyadic interval. The familiar two-of-three bit patterns (i,t+1)=(0,0),(0,1),(1,0) are literal: the first can be viewed as the parent slot, the other two as named children, and the excluded 11 would introduce a carry in Pascal transport.

For each shell sum the known canonical carries of its eligible gates. A sign contributes only at an output congruent to H/2. Read **one XOR of all those signs per nonempty shell**. Cumulative XOR gives all requested outputs, with each sign entering only through a single shell. This is exact minimum for the induced frozen-sign lift: a gate's column is the unit step starting at its shell, and step columns from distinct shells are independent. Rank is exactly the number of nonempty shells. Equivalently, differencing adjacent outputs diagonalizes the overlapping windows. Unmarked physical signs cannot restore a missing shell parity in this model. The same arithmetic gives a raw eligible-gate count 3^S−2^S through sample S, excluding t+1=0 from the ternary bit pattern. For actual prime H>=4, the ineligible-by-height wall i=0 further removes exactly 2^S−1 candidates.

## Actual-prime check, and why a nonzero sign XOR is not a failure

The replay uses ordinary full prime gaps starting at prime 2 through the prime 38891, and the first twelve dyadic times. At H=2 the half-modulus outputs occur precisely on the left wall: its original parity pattern is (1,0,0,…), invariant under this difference rule modulo 2. Active counts are exactly 1,2,4,…,2048; at H>=4 none of the active sites is on the left wall. At H=4 the first eleven nonempty shells begin at s=2, and through shell twelve the actual active counts are

    0,2,4,17,61,190,648,2042,6252,18881,57899,174429.

The actual marked XOR is nonzero in shells 4,6,11, but at each precision the known carry and input terms cancel the appropriate cumulative contributions: every sampled apex is 1. At H=128 only one eligible gate is active over the whole census, in shell twelve, and its sign XOR is one. At H=256 none is active. Neither mark scarcity nor XOR cancellation has been shown for all actual primes, and restricting to sampled depths does not prove the intermediate wall.

```js
function wall(S){
 const N=(1<<S)-1,P=[];
 const c=new Uint8Array(100000);
 for(let p=2;p<c.length && P.length<N+2;p++)if(!c[p]){
 P.push(p);for(let i=p*p;i<c.length;i+=p)c[i]=1;
 }
 let y=P.slice(1).map((p,j)=>p-P[j]);const rows=[y];
 for(let t=0;t<N;t++){y=y.slice(1).map((x,j)=>Math.abs(x-y[j]));rows.push(y);}
 const result=[];
 for(let k=1;k<=8;k++){
  const H=1<<k, count=Array(S).fill(0),xor=count.slice(),B=count.slice(),direct=count.slice();
  for(let t=0;t<N;t++)for(let j=0;j<N-t;j++){
   if(j&(t+1))continue;
   let shell=31-Math.clz32(j|(t+1));
   const u=rows[t][j]&(H-1), v=rows[t][j+1]&(H-1),q=rows[t+1][j]&(H-1),d=v-u,sg=((d-q)&(H-1))===0?1:-1;
   B[shell]^=(((sg*d-q)/H)&1);
   if(q===H/2){count[shell]++;xor[shell]^=+(rows[t][j+1]<rows[t][j]);}
  }
  let b=0;for(let s=1;s<=S;s++){
   for(let j=(1<<(s-1));j<(1<<s);j++)b^=+(!!(rows[0][j]&H));
   if(s===1)b^=+(!!(rows[0][0]&H));
   const v=B.slice(0,s).reduce((a,z)=>a^z,0)^xor.slice(0,s).reduce((a,z)=>a^z,0)^b;
   const qi=rows[(1<<s)-1][0];if(v!==+(!!(qi&H)))throw Error('bit');
   direct[s-1]=qi;
  } result.push({H,count,xor,direct});
 } return {S,last:P.at(-1),result};
}
const a=wall(12);
if(a.last!==38891 || a.result.some(r=>r.direct.some(x=>x!==1)))throw Error("prime fixture");
if(a.result[1].count.at(-1)!==174429 || a.result[6].count.at(-1)!==1)throw Error("shell count");
```
