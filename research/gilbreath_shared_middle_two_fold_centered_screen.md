# Share the middle parent before taking a second Gilbreath difference

The [hole-preserving screen](https://github.com/eliottcassidy2000/math/blob/15eed7d11ab53063eb75de6df0a642f7be130d5a/research/gilbreath-centered-gcd-keep-holes-through-folds.md) still constructs adjacent folded values from independent realizations of their common input. Enforcing just that shared input gives a substantially stronger finite certificate on actual prime blocks, without supplying any exact row-two height.

## Exact update for the shared-middle relaxation

Use the centered gcd/parity/range screen S_i(t) at each depth and column. Initialize C(2)=S(2), take the usual independent set propagation for C(3), and use the following update for t≥4. For every y∈C_(i+1)(t−2) compute
```
L_y = { |x−y| : x∈C_i(t−2) }     ∩ C_i(t−1),
R_y = { |z−y| : z∈C_(i+2)(t−2) } ∩ C_(i+1)(t−1).
C_i(t) = S_i(t) ∩ union over y of { |l−r| : l∈L_y, r∈R_y }.
```
The actual choices always survive by induction. Taking a Cartesian product of the pooled L and R before the difference would instead allow one choice of y on the left and another on the right. Another implementation keeps a bitset of supporting middle labels for each candidate l or r and checks for nonempty intersection before taking the difference. Inside one such footprint this preserves exactly the common-middle witness, not all correlations over the complete cone. If the maximum candidate height is H, work is at most cubic in H per cell in the direct implementation, or quadratic bitset intersections in the support-mask implementation.

## Actual improvement

From consecutive primes 83,89,97,101,103,107, the depth-two summaries are {1}, {1,3}, {0}. Independent propagation makes the depth-three parents {0,2} and {1,3}, allowing {1,3} at depth four. But y=1 yields parents (0,1), and y=3 yields (2,3). Both force 1. The value 3 required picking different middle values.

On all odd-prime half-gaps with endpoint below 100,000, through depth 48, recursive shared-middle propagation strictly reduced the independent sets at 325,144 cells. It lowered the upper endpoint at 324,832 cells and certified height ≤1 at 17,518 cells that the independently propagated sets did not certify. These counts are **recursively accumulated**, not improvements from one isolated two-fold test. A largest cap decrease is depth 4 in the block 34057,34061,34123,34127,34129,34141: 30 becomes 4, with actual height 4. A separate exact replay verifies every surviving actual entry; it is used only for validation.

Archive connections: the [joint-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) separates independent witnesses from compatible ones, the [Petersen query recurrence](https://github.com/eliottcassidy2000/math/blob/8f34b05ee3b25f6fe49a691b4c42f5cd8878a19d/research/petersen_one_adaptive_seam_exact_ten_reads_20261215.md) preserves labelled candidates, and [the constant-core exact formula](https://github.com/eliottcassidy2000/math/blob/b10c1a52deefddc1b046801cb761b41dac10e449/research/gilbreath_three_centered_windows_constant_core_exact_apexes.md) is an example where tracking common input determines all three values. No infinite-wall guarantee follows from this finite improvement.

```js
console.log((()=>{
const lim=100000,mark=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!mark[p])for(let j=p*p;j<lim;j+=p)mark[j]=1;
const P=[];for(let p=3;p<lim;p+=2)if(!mark[p])P.push(p);const z=P.slice(1).map((p,i)=>(p-P[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function reg(i,t){let g=0,lo=z[i],hi=z[i],x=0;for(let j=0;j<=t;j++){let a=z[i+j];g=gcd(g,a-z[i]);lo=Math.min(lo,a);hi=Math.max(hi,a);if(!(j&~t))x^=a;}if(!g)return new Set([0]);let k=g;while(k%2===0)k/=2;let v=(((x/(g/k))|0)&1)*g; let S=new Set();for(;v<=hi-lo;v+=2*g)S.add(v);return S;}
let I=[],C=[],older=[],full=z,first=null,largest=null,counts={strict:0,upper:0,lower:0,binary:0 };
for(let t=1;t<=48;t++){
 full=full.slice(1).map((x,j)=>Math.abs(x-full[j]));
 if(t===1)continue;
 let nextI=[],nextC=[];
 for(let i=0;i<z.length-t;i++){
   let S=reg(i,t),A=new Set(),B=new Set();
   if(t===2){A=S;B=S;}else{
   for(let x of I[i])for(let y of I[i+1]){let w=Math.abs(x-y);if(S.has(w))A.add(w);}
   if(t===3)B=A;else for(let y of older[i+1]){
      let L=[],R=[]; for(let x of older[i]){let w=Math.abs(x-y);if(C[i].has(w))L.push(w);}
      for(let x of older[i+2]){let w=Math.abs(x-y);if(C[i+1].has(w))R.push(w);}
      for(let a of L)for(let b of R){let w=Math.abs(a-b);if(S.has(w))B.add(w);}
   }}
   if(!B.has(full[i])||[...B].some(v=>!A.has(v)))throw Error(JSON.stringify({i,t,S:[...S],A:[...A],B:[...B],seen:full[i]}));
   if(B.size<A.size){
     counts.strict++;const hi=Math.max(...B),old=Math.max(...A);if(hi<old)counts.upper++;if(Math.min(...B)>Math.min(...A))counts.lower++;if(hi<=1&&old>1)counts.binary++;
     if(!first)first={i,t,actual:full[i],prime:P.slice(i,i+t+2),old:[...A],new:[...B],older:older.slice(i,i+3).map(S=>[...S]),children:C.slice(i,i+2).map(S=>[...S])};
     if(hi<old&&(!largest||old-hi>largest.oldHi-largest.hi))largest={i,t,oldHi:old,hi,actual:full[i],prime:P.slice(i,i+t+2),old:[...A],new:[...B]};
   }
   nextI.push(A);nextC.push(B);
 }
 I=nextI;older=C;C=nextC;
}return {counts,first,largest};
})());
```
