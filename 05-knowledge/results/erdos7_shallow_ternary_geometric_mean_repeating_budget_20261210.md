# Erdős #7: multiply the survival inequalities *across* ternary leaves

This strengthens [Shannon's ten-cofactor count](https://github.com/eliottcassidy2000/math/commit/6279f0b74db38681f35b7a450847378269598f11) using [Erdős's prime-slab conditional survival bound](erdos7_shallow_ternary_prime_slab_debt_erdos_20261210.md). A hypothetical finite distinct odd covering system of ternary depth at most two must have at least **12 distinct genuinely repeating 3-free cofactors**, with no bound on the depth at 5 or other primes.

| Live leaves ν | Minimum distinct repeating cofactors | Minimum if 5 never genuinely repeats |
|---:|---:|---:|
| 5 | 12 | 18 |
| 6 | 18 | 26 |
| 8 | 37 | 55 |
| 9 | 52 | 76 |

The only live counts after excluding pure 3-power rules are 5,6,8,9: one pure mod-3 rule deletes three leaves, one pure mod-9 rule deletes one, and they can overlap or be disjoint. The numbers are necessary conditions; no realization or unrestricted solution is claimed.

## A product ledger instead of a sum of leaf deficits

At a live leaf u let m_(p,u) be the number of extra labels at a prime cofactor p, and let C_u be the sum of the weights w(q) of the composite extras (with multiplicity). In the primary-only distortion measure used in the linked notes, the extras must cover mass >τ=1463/2000. The conditional prime-slab bound plus the union bound for the composite extras therefore gives
`Π_p (1−m_(p,u) w(p)) < 1−τ+C_u.`
This uses conditional survival, not independence. Multiply over all live leaves. The arithmetic–geometric mean then gives
`Π_p Π_u (1−m_(p,u) w(p)) < (1−τ+(Σ_u C_u)/ν)^ν.`
The right side is positive even without composite marks.

A cofactor can repeat on at most four leaf activations counted with multiplicity. A prime cofactor has at most two extras at one leaf and can achieve two on at most one leaf, because three rules then coincide in activity and the depth-two rule lives on only one leaf. Consequently for each prime
`Π_u(1−m_(p,u) w(p)) ≥ (1−2w(p))(1−w(p))². `
Indeed the extremal permitted counts are two, one, one: the product for four singles is no smaller, and reducing the number of extras can only increase the product. For a composite q the total contribution to Σ C_u is at most 4w(q). These are global capacities; they do not allow the smallest prime or heaviest composite to be used as a fresh entry at every leaf.

Let a of the R distinct repeating cofactors be prime. Sort allowed prime and composite labels separately by decreasing w, writing p_i and q_j for their labels. A necessary condition for this split is
`Π_(i≤a) [(1−2w(p_i))(1−w(p_i))²] < (1−τ+(4/ν) Σ_(j≤R−a)w(q_j))^ν.`
Using the largest weights in each category makes the left smaller and the right larger, so it is valid even if those extrema cannot arise simultaneously. The same test can omit p=5. Feasibility in this relaxation is monotone in the available label budget, by adding another composite factor to its right-hand side. For example at ν=5 and R=12 the only prime-label counts that survive this necessary test are 6,7,8. Neither all primes nor all composites can explain the first allowed total. Other splits are supplied by the replay.

## Finite rational certificate

Weights use the inherited distortion thresholds w(q)=q⁻¹Π_(p|q)c_p with c_p≤p^(1/4), hence w(q)≤q^(-3/4). Sort exact rational weights through q=4000 separately in the two categories. The code explicitly checks that unseen larger q cannot reach the 81st position, which also permits removing 5. It does not assume the weights are monotone with the prime labels: the threshold jump after 100 can reverse their order. No root or logarithm enters the exact comparisons.
```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const cmp=([a,b],[c,d])=>a*d-c*b;
const pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const N=4000, cap=80, tau=f(1463,2000);
const cp=p=>p===5?750:p<25?700:p<100?670:600;
const ps=[], cs=[];
for(let q=5;q<=N;q+=2)if(q%3){
 let n=q, primes=[];
 for(let p=5;p*p<=n;p+=2)if(n%p===0){primes.push(p);while(n%p===0)n/=p;}
 if(n>1)primes.push(n);
 let w=f(1,q);for(const p of primes)w=mul(w,f(1000,cp(p)));
 (primes.length===1&&primes[0]===q?ps:cs).push({q,w});
}
for(const a of [ps,cs]){
 a.sort((x,y)=>cmp(y.w,x.w)>0n?1:cmp(y.w,x.w)<0n?-1:0);
 if(cmp(mul(pow(a[cap].w,4),f(N**3)),f(1))<=0n)throw Error("unaccounted tail");
}
const comp=x=>sub(f(1),x);
function limits(ps,v,R){
 const PP=[f(1)], CC=[f(0)];
 for(let i=0;i<R;i++){
  let w=ps[i].w;PP.push(mul(PP[i],mul(comp(mul(f(2),w)),pow(comp(w),2))));
  CC.push(add(CC[i],mul(f(4),cs[i].w)));
 }
 return Array.from({length:R+1},(_,i)=>i).filter(i=>compare(PP[i],CC[R-i]));
 function compare(p,c){const s=add(comp(tau),mul(c,f(1,v)));return cmp(p,pow(s,v))<0n;}
}
const vlist=[5,6,8,9];
const out=vlist.map(v=>{
 const find=bank=>{for(let R=1;R<=cap;R++){let a=limits(bank,v,R);if(a.length)return [R,a];}return null;};
 return [v,find(ps),find(ps.filter(p=>p.q!==5))];
});
const expected=[[5,[12,[6,7,8]],[18,[7,8,9,10,11]]],[6,[18,[7,8,9,10,11,12]],[26,[13]]],[8,[37,[15,16,17,18,19,20]],[55,[21,22,23,24,25,26,27,28]]],[9,[52,[20,21,22,23,24,25,26]],[76,[28,29,30,31,32,33,34,35]]]];
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("unexpected budget table");
console.log(out);
```
