# The five-adic interval clock has two quadratic branches

Use the [uniform return recurrence](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md), f_s=H(T_s)/49 and s≥2. At p=5 all three clocks have six root phases modulo the 31-step mark. Five are simple in each. The sixth dies immediately in both Paley-containing clocks, but in the interval–interval clock it has two quadratic branches. Therefore for k≥3 the interval clock has **15** classes modulo (31·5^{k−1}) with 5^k | f_s (five simple classes and ten replicated classes on the finer period). Each Paley-containing clock has exactly five. The natural densities are obtained by dividing those counts by (31·5^{k−1}).

## Computation and lift

Let T(x,y,z,w)=(y,z,w,2w−x), so (T^{31}≡I\bmod 5). For a marked state v at a mod-five root, test the first read of ((T^{31}-I)v/5\bmod5). A unit gives a unique lift at every level by the ordinary matrix binomial argument. A zero with nonzero value mod25 dies. For the interval clock the lone other state is s=31, with (f_{31}≡50\bmod125). Along that marked phase use (S=T^{31}=I+5B). Since the constant and the first forward difference are divisible by 25 there, ((S^u v)_1/25) has an integral binomial expansion, and its reduction modulo five is a quadratic (every term of order ≥3 vanishes). Its values at u=0,…,4 are 2,0,4,4,0, so it is (2u²+u+2\bmod5) and has two simple roots, u=1 and 4.

For completeness, each root of this quadratic lifts uniquely as a phase u mod higher powers of five. In fact for a change (u\mapsto u+5^r b), r≥1, the normalized linear change is (5^r b(4u+1)\bmod5^{r+1}). Terms of degree ≥3 have original coefficients divisible by (5^{j-2}); their binomial difference is divisible by (5^{r-\lfloor\log_5 j\rfloor}) using Vandermonde and (v_5(\binom{5^r b}{i})≥r-v_5(i)). Hence they vanish in that comparison, as (j-2-\lfloor\log_5 j\rfloor≥1) for j≥3. This proves the unique lift of each u. Divisibility by 5^k for these branches only requires u mod (5^{k−2}), whereas the simple branches require u mod (5^{k−1}). That accounts for the ten copies in the common index modulus.

## Exact finite replay

```js
const starts=[[81281,95481,190337,367099],[82467,97335,193995,373797],[83673,99225,197721,380619]];
const step=(v,m)=>[v[1],v[2],v[3],(2*v[3]-v[0]+m)%m];
function walk(v,m){for(let t=0;t<31;t++)v=step(v,m);return v;}
for(let i=0;i<4;i++){const a=Array.from({length:4},(_,j)=>+(i===j));
 if(walk(a,5).join()!==a.join())throw Error("period");
}
const out=starts.map(a=>{
 let v=a.map(x=>x%125),roots=0,unit=0,dead=0,extra=[];
 for(let s=2;s<=32;s++){
  if(v[0]%5===0){roots++;let w=walk(v,125);
   if((w[0]-v[0])%25)unit++;
   else if(v[0]%25)dead++;
   else {let seq=[];for(let j=0,u=v;j<5;j++,u=walk(u,125))seq.push(u[0]/25);extra.push([s,seq]);}
  }
  v=step(v,125);
 }
 return [roots,unit,dead,extra];
});
if(JSON.stringify(out)!=="[[6,5,0,[[31,[2,0,4,4,0]]]],[6,5,1,[]],[6,5,1,[]]]")throw Error(out);
```
These are properties of divisibility inside uniformly joined orbit counts, not assertions about prime cofactors or the Chan–Pak conjecture.
