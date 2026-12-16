# The variable-switch wheel needs padding divisible by 15, and 15 works

For the [variable-height hidden-switch gadget](https://github.com/eliottcassidy2000/abstract-structures/blob/03beddf50fe260838053b80c7589691aa8190010/abstract-concepts/gilbreath-variable-hidden-switch-common-prime-wheel.md), assume the stated three initial and three terminal padding gaps, constant odd padding h, and half-gap heights h·v and h·(v+1). To give the union of all words a common admissible residue, h must be divisible by **15**. This is sharp at 14 switches: h=15 gives a raw span **29,760**, using the common translation residue represented by 63,317 and
```
v = 6,76,32,44,9,27,62,20,5,55,16,46,42,32.
```
That span is optimal with those two fixed parameters h and z, not claimed optimal over all possible translations, paddings or switch families.

If 3 does not divide h, the four initial candidate addresses cover all residues mod 3. If 5 does not divide h, scale by the invertible 2h locally. To keep four consecutive initial slots nonzero mod 5, they must start at 1 and finish at state 4. A state s is the current pair-start residue. Keeping all five new candidate addresses nonzero permits exactly
```
state s → next, using v modulo 5
1 → 4 (v=0) or 3 (v=2)
2 → 3 (v=4)
3 → 4 (v=4)
4 → 3 (v=3).
```
Starting from 4, the state alternates 3,4 and never reaches the required terminal state 1 (four final slots must likewise be 1,2,3,4). So changing any number of strides cannot evade the prime 5 gate under this padding model.

For fixed h,z the exact finite optimizer is a directed acyclic graph in the integer coordinate (address−z)/(2h). To complete another switch from s to t=s+2v+3, test the two possible midpoint slots s+v,s+v+1 and the last three slots t−2,t−1,t. Past gadgets affect this decision only through s. After 14 steps test the three terminal slots and take the first end. There are 77 positions in the union; testing primes through 77 proves admissibility. The routine also reduces the h=105,z=1 witness from 401,100 to the exact fixed-parameter minimum 218,400.

~~~js
function solve(h,z,K){
 const H=2*h,M=14;
 const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
 const P=Array.from({length:76},(_,i)=>i+2).filter(prime);
 const ok=Array.from({length:K+1},(_,s)=>P.every(p=>(z+H*s)%p!==0));
 if(!ok.slice(0,4).every(Boolean))return null;
 const pre=[new Int32Array(K+1).fill(-1)];pre[0][3]=0;
 for(let j=0;j<M;j++){
  const old=pre.at(-1),now=new Int32Array(K+1).fill(-1);
  for(let s=0;s<=K;s++)if(old[s]>=0)for(let v=2;s+2*v+3<=K;v++){
   const t=s+2*v+3;
   if(now[t]<0&&ok[s+v]&&ok[s+v+1]&&ok[t-2]&&ok[t-1]&&ok[t])now[t]=s;
  }
  pre.push(now);
 }
 const end=pre[M].findIndex((v,s)=>v>=0&&s+3<=K&&ok[s+1]&&ok[s+2]&&ok[s+3]);
 if(end<0)return null;
 const choices=[];
 for(let j=M,t=end;j;j--){const s=pre[j][t];choices.unshift((t-s-3)/2);t=s;}
 return {span:H*(end+3),choices};
}
if(solve(105,1,1040).span!==218400)throw Error("h=105");
const best=solve(15,63317,992);
if(best.span!==29760||String(best.choices)!=="6,76,32,44,9,27,62,20,5,55,16,46,42,32")
 throw Error("h=15");
~~~

The overlap and apex-parity conclusions follow from the same gadget identity with odd h. The residue witness z is not asserted prime, and consecutive-prime realization of a fixed word is still conditional. The [polynomial span bound](https://github.com/eliottcassidy2000/math/blob/1c576c59efd579aaf65a0fd27c02bf8e3c12a04d/research/ramanujan_gilbreath_variable_switch_polynomial_admissible_span.md) is an independent asymptotic statement.
