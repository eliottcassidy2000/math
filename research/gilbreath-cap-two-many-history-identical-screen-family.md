# Arbitrarily many independent histories on a single centered screen record

Extend the [endpoint alias and conditional prime lift](https://github.com/eliottcassidy2000/math/blob/c255b2f41b2f2abd31d614d0a0d81a03783e6561/research/gilbreath-cap-two-prime-endpoint-alias-and-dyadic-conditional-lift.md) from two editable endpoints to arbitrarily many editable interior sites. For k≥1 take 8k+4 raw half-gaps, the periodic tape (3,1,4,2). At sites t_j=8j+4, j=0,…,k−1, independently keep the 3 or replace it by 1.

**Common reports.** All ordinary parities agree even at the raw row, hence at all depths. Any raw window of four or more sites contains the untouched three values 1,2,4. Those force minimum 1, maximum 4, and centered gcd 1. The third difference row is all even, as shown below, and every higher row stays even. Thus all centered screens from depth three through the apex are literally {0,2}, for all 2^k choices. No clipping is needed.

**The exact hidden register.** The unedited third row is zero. Changing the 3 at site t affects only the four windows beginning t−3,…,t. Their third-fold values, in order, are (0,0,2,2), by four explicit four-entry calculations. No window meets two edited sites. Thus the third row consists of k independently optional disjoint pairs of twos at (t_j−1,t_j), everything else zero. This is a rank-k binary register after dividing by two. Exactly k bits are necessary and sufficient to recover this whole row from the common record, including adaptive readouts with binary replies and worst-case depth. For a specified descendant the necessary information can be smaller: its value divided by two is the named linear form on the register obtained by scanning its Pascal submask and selecting optional pairs whose intersection with that submask has odd cardinality. In particular its answer requires either zero bits if that form vanishes or one arbitrary linear probe otherwise. For a bank of named descendants replace the single form by their span; the rank is both achievable by basis reads and an information-theoretic lower bound. This is the four-vertex XOR cancellation for each pair of marked sites, not a claim that its bit stays necessary after projection to one apex.

**Prime scope.** The rank-k family above is unconditional for supplied tapes. The same odd scaling and CRT guard construction in the linked endpoint paper gives it on consecutive primes conditional on Dickson: choose one odd scale divisible by the odd primes through the tuple size; insert even scaled full gaps; use distinct guard primes beyond the span to forbid every unused offset; invoke the admissible prime-tuple conjecture separately for each history. That preserves all common reports after rescaling. No unconditional arbitrarily large prime realization or infinite prime-wall failure is claimed.

~~~js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])),G=(a,b)=>b?G(b,a%b):Math.abs(a);
function S(a){let d=a.length-1,g=a.reduce((g,v)=>G(g,v-a[0]),0),r=Math.max(...a)-Math.min(...a),b=a.reduce((u,v,j)=>(j&d)===j?u^v:u,0);if(!g)return [0];let out=[];for(let i=(b&(g&-g))?g:0;i<=r;i+=2*g)out.push(i);return out}
let changes=0,checks=0;
for(let k=3;k<=11;k++){for(let q=0;q<(1<<k);q++){let a=Array.from({length:8*k+4},(_,i)=>[3,1,4,2][i%4]);let target=Array(a.length-3).fill(0);
 for(let j=0;j<k;j++)if((q>>j)&1){let t=8*j+4;a[t]=1;target[t-1]=target[t]=2;}
 if(String(D(D(D(a))))!==String(target))throw Error(q);
 for(let i=0;i+3<a.length;i++)if(String(S(a.slice(i,i+4)))!=='0,2')throw Error(JSON.stringify(a.slice(i,i+4)));
 checks++;changes+=target.filter(x=>x).length;}}
console.log({checks,changes});
~~~
