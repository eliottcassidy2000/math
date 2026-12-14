# Full invisible exponent classification at residual 263

The [packing bound](https://github.com/eliottcassidy2000/math/commit/db15e044c8f5cf2a47b4f078821a0d1533579ead) gives τ(U)≤22 whenever the hard 131→263 baseline has only three companion representations, even with repeated factors. The remaining finite classification gives the sharper **τ(U)≤20**, and maximum total multiplicity **Ω(U)≤15**. The sharp τ bound is attained infinitely often under Dickson; the Ω maximum is a residue-box possibility, not a claim of prime realization.

Write U=∏q_i^e_i, let x_i be its prime logs modulo 131 up to sign, and put S={0,±1,±2,±46,±47,±48,±49,±50}. Necessary and sufficient for invisibility on this factorization is ∑e_i x_i=46, with ∑y_i x_i outside S for all y in ∏[-e_i,e_i] except 0 and ±e. Logs at distinct prime coordinates cannot coincide: their ratio would be an additional read. The packing bound leaves 44 nonempty exponent partitions. The replay enumerates all 44 with exact integer arithmetic: 26 admit a marked log word; 18 do not. It prunes a partial marked word only when a nonzero signed combination already visits S: padding it with zeros will never make it an excluded extremal word. The final coordinate is fixed by the target residue.

Two witnesses for τ=20 are e=(4,1,1), x=(3,66,99), and e=(9,1), x=(67,98). In the latter choose a fixed private prime q>263 at log 67. Prescribe v_q(X)=9 and keep the baseline hard progression and marked valuations at 2,3,131, freezing one more digit to ensure units. The remaining cofactor has log 98 once the input is on the companion minus phase. Dickson on the input and both stripped row cofactors realizes this infinitely often, including direct-row count one, just as in the two-prime split note. The Ω=15 log witness is the single exponent e=15 with x=38; primality of the corresponding polynomial input is a different test. Counts here are ordered by distinct exponent levels and unordered within each equal-exponent level, and quotient out prime signs, which do not affect invisibility on the minus phase.

```js
const S=new Set([0,1,2,46,47,48,49,50,81,82,83,84,85,129,130]);
const mod=x=>(x%131+131)%131,A=[];
function partitions(e,max,t){
 if(e.length)A.push(e);
 for(let a=1;a<=max&&t*(a+1)<=22;a++)partitions([...e,a],a,t*(a+1))
}
partitions([],21,1);
let lawful=0,maxTau=0,maxOmega=0,logWitness=[];
for(const e of A){
 let n=0,w=null;
 function go(x,i,sum,states){
   const a=e[i],last=i===e.length-1,lo=i&&a===e[i-1]?x[i-1]+1:1;
   for(let b=lo;b<131;b++){
     if(x.includes(b)||last&&mod(sum+a*b)!==46)continue;
     let next=[],fail=false;
     for(const [v,z] of states){
       for(let j=-a;j<=a;j++){
         const nz=z&((j===0?1:0)|(j===a?2:0)|(j===-a?4:0)),nv=mod(v+j*b);
         if(S.has(nv)&&(last?!nz:!(nz&1))){fail=true;break}
         next.push([nv,nz]);
       }
       if(fail)break;
     }
     if(fail)continue;
     if(last){n++;w??=[...x,b]}
     else go([...x,b],i+1,sum+a*b,next);
   }
 }
 go([],0,0,[[0,7]]);
 if(n){lawful++;maxTau=Math.max(maxTau,e.reduce((a,b)=>a*(b+1),1));maxOmega=Math.max(maxOmega,e.reduce((a,b)=>a+b,0));logWitness.push([e,n,w])}
}
if(A.length!==44||lawful!==26||maxTau!==20||maxOmega!==15)throw Error('classification');
console.log(logWitness);
```
