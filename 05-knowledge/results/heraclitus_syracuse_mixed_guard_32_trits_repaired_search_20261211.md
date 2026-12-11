# The repaired Syracuse worst-case mixed guard reaches 32 extra trits

2026-12-11. **FINITE-EXACT.** Use [the repaired unequal-zero predicate](heraclitus_syracuse_unequal_zero_carry_and_repaired_reverse_filter_20261211.md) and [Riemann's mixed guard criterion](riemann_syracuse_reverse_carry_mixed_guard_through_22_20261211.md). The first budget with 32 extra ternary digits of ambiguity is **55**. At that ternary precision the exact minimum binary guard is zero through budget 54 and equals d−54 bits for every d≥55.

At d=55, a width-25 witness with terminal carry 2·3^32 has multiplicity rows
```
A: 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,2,8,10,30,3
B: 4,3,1,0,7,1,0,0,3,2,2,0,6,0,0,3,5,1,1,10,4,1,1,0,0
```
The integer address numerator of A minus that of B equals 2·3^(32+25), checked directly in the replay. The repaired reverse search excludes all s≥32 at budget 54 (hence at every earlier budget by monotonicity, padding shared terminal delays). It also excludes s≥33 at 55, so G(55)=32.

To beat reduced cost q=55 in the mixed guard, impose q≤54 in the strict height bound 3^(s+j−q+1)<2^j−1 at s=32. For a witness, j≥55; this inequality restricts j≤56 (and continues to fail at every larger j since the left side grows by 3 and the right side by less than 3). The possible budgets 55 and 56 would have to achieve s≥33 and s≥34, respectively. The first is excluded above, and the second is excluded by checking its only possible primitive carry. At the first activation budget the exact witness cannot have any common terminal delay or empty trailing slot: trimming would contradict the smaller-budget exclusion. Padding common terminal delays gives the optimal cost at all subsequent budgets. This concerns observation, not Syracuse convergence.

The same predicate also independently passes the targeted upper checks G(52)≤29, G(53)≤30 and G(54)≤31, and the valuation-33 and valuation-34 comparisons at 55 and 56 used in the preceding guard work. These checks retain zero carries with unequal counts.

## Exact replay

```js
function make(D){
 const P=Array.from({length:D+1},(_,i)=>1n<<BigInt(i)),mm=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map()));
 function yes(i,j,v){
 if(i<j)return yes(j,i,-v);
 if(i===j&&!v)return true;
 if((v&1n)||3n*v>2n*(P[i]-1n)||-3n*v>2n*(P[i]-P[i-j]))return false;
 const C=3n*v/2n+1n-P[i-j];if(!C)return true;
 const M=mm[i][j];if(M.has(v))return M.get(v);let w=C,k=0;
 for(;k<=i&&!(w&1n);k++,w>>=1n)if(i-k<=j&&yes(i-k,i-k,w)){M.set(v,true);return true;}
 if(k<=i){let g=i-k;
 for(let b=Math.min(j,g-1);b>=0;b--)if((g!==i||b!==j||v!==0n)&&yes(g,b,w-1n+P[g-b])){M.set(v,true);return true;}
 if(g<=j)for(let a=g-1;a>=0;a--)if(yes(a,g,w-P[g-a]+1n)){M.set(v,true);return true;}
 } M.set(v,false);return false;}
return yes;}
const hi=make(56);
function exclude(d,s){
 const g=3n**BigInt(s),lim=(1n<<BigInt(d))-1n;
 for(let a=1n;3n*a*g<lim;a++)if(a%3n&&hi(d,d,2n*a*g))throw Error([d,s,String(a)]);
}
for(const [d,b] of [[52,29],[53,30],[54,31],[55,32],[56,33]])
 for(let s=35;s>b;s--)exclude(d,s);
const A=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,2,8,10,30,3],B=[4,3,1,0,7,1,0,0,3,2,2,0,6,0,0,3,5,1,1,10,4,1,1,0,0];
function num(C){
 let a=0n,i=0,k=C.length;
 for(let j=0;j<k;j++)for(let u=0;u<C[j];u++){i++;a+=3n**BigInt(j)*2n**BigInt(55-i+k-j);}
 if(i!==55)throw Error("count");
 return a;
}
if(num(A)-num(B)!==2n*3n**57n)throw Error("terminal witness");
```

## 33-trit extension

The next activation is **57**, with minimum binary guard zero through 56 and d−56 thereafter. A directly verified width-16 witness at d=57 is
```
A: 0,0,0,0,0,0,0,0,2,0,0,0,10,41,1,3
B: 10,7,1,11,1,0,1,2,5,1,1,10,4,2,1,0
```
and has carry 2·3^33. The numerical height bound and the repaired reverse predicate exclude valuations 33 and 34 at 56, so monotonicity rules out activation before 57. The same strict comparison with q≤56 permits only j=57,58,59 for a better guard. Their required valuations are at least 34,35,36 respectively. These are the maximum allowed by the height bound at their budgets, and the candidate counts are 2,1,1, all excluded. Thus G(56)=32 and G(57)=33.

Append this in the same replay (or create a fresh predicate with a larger budget):
```js
const has=make(59);
for(const [d,s,N] of [[56,33,3],[56,34,1],[57,34,2],[58,35,1],[59,36,1]]){
  const g=3n**BigInt(s),lim=(1n<<BigInt(d))-1n;let count=0;
  for(let a=1n;3n*a*g<lim;a++)if(a%3n){
    count++;if(has(d,d,2n*a*g))throw Error([d,s,String(a)]);
  }
  if(count!==N)throw Error([d,s,count]);
}
const A57=[0,0,0,0,0,0,0,0,2,0,0,0,10,41,1,3],B57=[10,7,1,11,1,0,1,2,5,1,1,10,4,2,1,0];
function num57(C){
 let a=0n,i=0,k=C.length;
 for(let j=0;j<k;j++)for(let u=0;u<C[j];u++){i++;a+=3n**BigInt(j)*2n**BigInt(57-i+k-j);}
 if(i!==57)throw Error("count57");
 return a;
}
if(num57(A57)-num57(B57)!==2n*3n**BigInt(33+A57.length))throw Error("terminal witness57");
```
