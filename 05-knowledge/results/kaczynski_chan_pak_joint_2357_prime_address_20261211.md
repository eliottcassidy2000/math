# A joint {2,3,5,7} address on the same physical tournament switch

Euler’s fixed-order A^r B^s transfer carries a binary and a ternary dial. It also carries simultaneous **5-adic and 7-adic** higher lifts. For every sufficiently large order, one of twelve short templates gives all four noncritical reads at once. The low residues are determined by the chosen branch; this result does not assert a common guard that selects their values or an arbitrary real height.

Use the unbounded A/B contact language of the ten-vertex seed and let H be the lower Hamilton count. Write the added word as w A^r B^s with |w|+r+s=N−10. Choose (w,u,v) from the table below according to N−10 modulo 12; take r≡u and s≡v modulo 12. Starting from any sufficiently deep baseline r_0,s_0 in that branch, put r=r_0+12j and s=s_0−12j. For each p in {2,3,5,7}, the resulting analytic continuation of the count at p has exact distance law
\[
 v_p(H(j)-H(j'))=\nu_p+v_p(j-j'),
 \qquad (\nu_2,\nu_3,\nu_5,\nu_7)=(6,2,1,1),
\]
for the surviving p-adic expression. For actual count reduction modulo p^d, it applies up to that depth whenever both runs are at least d, since the discarded bases then vanish modulo p^d. Thus, for target depths (d,e,f,g) at least (6,2,1,1), any
\[
 2^{d-6}3^{e-2}5^{f-1}7^{g-1}
\]
consecutive slots with both runs at least the deepest requested depth realize the full Cartesian product of lifts over the branch's baseline classes modulo (64,9,5,7). This follows by the bijections on residue classes and CRT; it uses no additional vertices on the fixed-order slice.

## Algebra behind the four simultaneous lanes

For a fixed head w, the count is an integer linear combination of terms a^r b^s with 0≤a,b≤4. To see this, use Hadamard's 36 unsigned bin monomials and condition on the exact bins touched by the A-run and then by the B-run. The success of first/last constraints is determined by these touched sets and the head assignment. The numbers of allocations onto each prescribed set are inclusion–exclusion sums of powers with base its subsets' sizes. The coefficients depend on w but not r,s.

At p discard the bases divisible by p; for a,b units the new j-base is U=(a/b)^12. For p=2,3,5,7 all U lie in 1+p^t Z_p with t=(4,2,1,1). If \(F(j)=\sum c_U U^j\), one has
\[
 \frac{F(j)-F(j')}{j-j'}\equiv F(1)-F(0)
               \pmod{p^{2t-v_p(2)}}.
\]
Indeed with u=log U, the sum of exponential terms of order at least two in the difference quotient has valuation at least 2t−v_p(2); the same holds in exp(u)−1−u. This follows directly from v_p(n!) and the fact that (j^n−j'^n)/(j−j') is integral. The offsets ν above lie strictly below this error order, so one nonzero derivative test proves the exact difference law at all depths.

To check the derivative valuations it suffices to compare one increment at fixed residue pair (u,v). For p=2, all U−1 are divisible by 16, so we need a^r b^s only modulo 8 to read the difference modulo 128; its period in exponents divides two. For p=3 the analogous mod-27 difference needs a^r b^s only mod 3. For p=5,7 the mod-p² differences need powers just mod p, of periods dividing 4 and 6, respectively. Thus the tests depend on r,s only modulo 12 once both runs kill the discarded bases. This is what allows a finite table to cover all large orders.

The last column below gives the change H(r+12,s−12)−H(r,s) modulo (128,27,25,49), evaluated at (36+u,48+v).
 
| (N−10) mod 12 | w | u | v | changes |
|---:|:---|---:|---:|:---|
| 0 | empty | 2 | 10 | 64, 9, 20, 14 |
| 1 | BB | 3 | 8 | 64, 18, 15, 14 |
| 2 | empty | 0 | 2 | 64, 9, 20, 14 |
| 3 | BB | 0 | 1 | 64, 9, 20, 21 |
| 4 | empty | 3 | 1 | 64, 18, 5, 28 |
| 5 | BB | 1 | 2 | 64, 18, 10, 42 |
| 6 | empty | 0 | 6 | 64, 9, 20, 14 |
| 7 | BB | 0 | 5 | 64, 9, 20, 28 |
| 8 | empty | 3 | 5 | 64, 18, 5, 14 |
| 9 | BB | 1 | 6 | 64, 18, 10, 21 |
| 10 | empty | 0 | 10 | 64, 9, 20, 7 |
| 11 | BB | 0 | 9 | 64, 9, 20, 7 |

The head is empty at even (N−10), and BB at odd (N−10). When r,s each tend to infinity, the real height H/4^(N−10) tends respectively to 5664 and 2301. For the empty head both first-visit success probabilities approach 1; for BB they approach (3/4)^2 and (1/2)^2 since both initial B contacts must miss all specified bins. The error is O((3/4)^min(r,s)) by the four-bin approximation. The literal arc remains +2 in all branches.

## Replay

The coefficients below are the 36-term unsigned certificate from [Hadamard's finite replay](https://github.com/eliottcassidy2000/math/commit/257c6fc8b23813d78cdf38f67a11922b8e8da4a7); a term is ([V,P,Q,R],coefficient). Evaluate a concatenated word modulo a small modulus by assigning each letter in turn to one of the labelled bins. V needs a visit, P first A, Q last B, and R both first A and last B. In Q, “empty” and “last A” can be merged.

~~~js
const coeff=[[[0,1,0,1],772],[[1,1,0,1],1396],[[0,0,0,1],1060],[[1,0,0,1],2328],[[0,2,0,0],1224],[[1,2,0,0],1800],[[0,1,0,0],4590],[[1,1,0,0],8574],[[0,0,0,0],3129],[[1,0,0,0],6551],[[0,1,1,1],258],[[1,1,1,1],256],[[0,0,1,1],308],[[1,0,1,1],434],[[0,2,1,0],1396],[[1,2,1,0],1248],[[0,1,1,0],4225],[[1,1,1,0],5580],[[0,0,1,0],2358],[[1,0,1,0],3557],[[2,1,0,1],624],[[2,0,0,1],1580],[[2,2,0,0],576],[[2,1,0,0],4560],[[2,0,0,0],4190],[[2,0,1,1],128],[[2,1,1,0],1560],[[2,0,1,0],1256],[[3,0,0,1],312],[[3,1,0,0],576],[[3,0,0,0],768],[[0,0,2,0],226],[[1,0,2,0],176],[[0,1,2,0],434],[[1,1,2,0],256],[[0,2,2,0],128]];
function compiler(data,mod){
let S=0, parts=[], ways=[[],[]], init=[],fin=[];
for(const [type,c] of data){let bins=type.flatMap((n,j)=>Array(n).fill(j)), rad=bins.map(x=>x===3?3:2),len=rad.reduce((a,b)=>a*b,1),acc=1,idx=rad.map(r=>{let old=acc;acc*=r;return old});init.push(S);fin.push([S+len-1,c%mod]);
for(let z=0;z<len;z++)for(let x=0;x<2;x++){let out=[];for(let i=0;i<bins.length;i++){let k=Math.floor(z/idx[i])%rad[i],t=bins[i],a=x===0;let q=t===0?1:t===1?(a||k?1:-1):t===2?(a?0:1):(a?1:k?2:-1);if(q>=0)out.push(S+z+(q-k)*idx[i])}ways[x][S+z]=out}
S+=len;}
const start=()=>Uint8Array.from({length:S},(_,i)=>init.includes(i)?1:0);
const end=()=>{let v=new Uint8Array(S);for(let [i,c] of fin)v[i]=c;return v};
const row=(v,x)=>{let o=new Uint8Array(S);for(let i=0;i<S;i++)if(v[i])for(let j of ways[x][i])o[j]=(o[j]+v[i])%mod;return o};
const col=(v,x)=>Uint8Array.from({length:S},(_,i)=>ways[x][i].reduce((a,j)=>a+v[j],0)%mod);
const rows=(v,w)=>[...w].reduce((a,c)=>row(a,+(c==="B")),v);
const cols=(v,w)=>[...w].reverse().reduce((a,c)=>col(a,+(c==="B")),v);
const dot=(v,w)=>v.reduce((a,t,i)=>a+t*w[i],0)%mod;
return {S,start,end,row,col,rows,cols,dot,read:v=>init.reduce((a,i)=>a+v[i],0)%mod};
}
const mods=[128,27,25,49], rows=[["",2,10,[64,9,20,14]],["BB",3,8,[64,18,15,14]],["",0,2,[64,9,20,14]],["BB",0,1,[64,9,20,21]],["",3,1,[64,18,5,28]],["BB",1,2,[64,18,10,42]],["",0,6,[64,9,20,14]],["BB",0,5,[64,9,20,28]],["",3,5,[64,18,5,14]],["BB",1,6,[64,18,10,21]],["",0,10,[64,9,20,7]],["BB",0,9,[64,9,20,7]]];
for (let i=0;i<12;i++) {
 const [w,u,v,check]=rows[i];
 if((w.length+u+v)%12!==i)throw Error("wrong order");
 const deltas=mods.map(m=>{
   const C=compiler(coeff,m);
   const H=(r,s)=>C.dot(C.rows(C.start(),w+"A".repeat(r)+"B".repeat(s)),C.end());
   return (H(48+u,36+v)-H(36+u,48+v)+m)%m;
 });
 if(deltas.join()!==check.join())throw Error([i,deltas,check]);
}
~~~
 
This is a simultaneous finite address construction for four primes, not exact absolute placement or a proof of tournament-count coverage.
