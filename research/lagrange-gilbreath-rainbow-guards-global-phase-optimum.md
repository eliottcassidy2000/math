# The 214 rainbow-guard budget is globally optimal in its two-tier model

[Shannon's rainbow matching](https://github.com/eliottcassidy2000/math/blob/d404c6493046a9eea3a86766a8e4e663e38fa048/research/shannon-gilbreath-sharp-witness-rainbow-guard-pairs.md) attained 214 fresh guards for one fixed phase. Now allow **every** small-wheel phase through 29 and **all 14** sharp {6,150} words in the [preceding phase census](https://github.com/eliottcassidy2000/math/blob/1528d7ce88afcb794b5d87065ab51b16db038dae/research/lagrange-gilbreath-sharp-witness-guard-wheel-budget.md). Keep the same rule that extra primes must exceed 492. The global optimum remains **214**, attained by exactly two reflected word/phase pairs. In particular, the two words maximizing [weight per span](https://github.com/eliottcassidy2000/math/blob/cd5d8eaff8c75c0ae15bcdfffcccc42256a01709/research/euclid-gilbreath-wheel-lift-weight-per-span.md) are not the ones maximizing rainbow savings, even though they tied at the preceding 283 single-guard cutoff.

## Lower bound

Let R be the remaining set of half-offsets in [0,984]. Let c(R) count primes p>492 occurring as a difference of two elements of R. A fresh prime can cover at most two sites. Each fresh prime covering two saves one guard and pays for a distinct color; hence at least |R|−c(R) guards are needed, whether or not those pairs can be chosen disjointly. There are only 72 primes in (492,984], so any phase with |R|≥287 is strictly above 214. Only 2,640 of 1,386,188 allowable word/phase choices lie below that discard bound. Applying the exact color test leaves just these two at 214, each with |R|=283 and c=69, and none below:
```
short positions   start residues mod 3,5,7,11,13,17,19,23,29
(3,4,10)          (2,1,3,2,1,16,14,3,28)
(5,11,12)         (1,1,3,10,7,5,13,7,5)
```
Attainment for the first is Shannon's explicit list of 69 disjoint pairs. Reflection of that list about the half-span carries it to the second case, without changing any pair color. This is why no extra matching search is needed in the global proof.

## Replay

The [named matching port](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) distinguishes the palette count from attainable disjoint incidence. Here the palette count is sufficient to **screen** all phases, and the matching is only needed at the two surviving reflected phases.
```js
const ps=[3,5,7,11,13,17,19,23,29],N=985;
const bits=Array.from({length:N},(_,x)=>1n<<BigInt(x)),ALL=(1n<<BigInt(N))-1n;
const wheel=ps.map(p=>Array.from({length:p},(_,q)=>
 bits.reduce((z,t,x)=>(2*x+q)%p===0?z|t:z,0n)));
function prime(n){for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>1;}
const colors=Array.from({length:492},(_,i)=>i+493).filter(prime);
function size(z){const s=z.toString(2);return s.length-s.replace(/1/g,'').length;}
let total=0,screened=0,best=214,ties=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++){
 const marks=[i,j,k],S=[0];
 for(let x=0;x<16;x++)S.push(S.at(-1)+(marks.includes(x)?3:75));
 const W=S.reduce((m,x)=>m|bits[x],0n),
 A=wheel.map(v=>v.map((m,q)=>[m,q]).filter(([m])=>!(m&W)));
 if(A.some(v=>!v.length))continue;
 function visit(i,R,phase){
  if(i===ps.length){
   total++;const n=size(R);if(n>286)return;screened++;
   const c=colors.filter(p=>R&(R>>BigInt(p))).length, low=n-c;
   if(low<best){best=low;ties=[];}
   if(low===best)ties.push([marks,phase.slice(),n,c]);
   return;
  }
  for(const [m,q] of A[i]){phase.push(q);visit(i+1,R&~m,phase);phase.pop();}
 }
 visit(0,ALL^W,[]);
}
if(total!==1386188||screened!==2640||best!==214||ties.length!==2)
 throw Error('global rainbow frontier');
```

Nothing here prices smaller extra primes or asserts an actual run of consecutive primes. The guarded progression gives a conditional occurrence under Dickson's conjecture.
