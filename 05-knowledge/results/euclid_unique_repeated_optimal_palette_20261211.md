# A nontrivial complete conductor is the unique repeated optimum

December 11, 2026. [Riemann's optimization theorem](https://github.com/eliottcassidy2000/math/blob/f26429564057aa82cde6d10aa66cd6e01b95d313/05-knowledge/results/riemann_repeated_palette_largest_complete_divisor_period_20261211.md) gives the minimum torsion order P(1)^r/C, where C is the largest integer all of whose nontrivial divisors are selected in the squarefree support of P, and 1 is not selected. It establishes that C is the least minimizing period. In fact:

**If C>1, it is the unique minimizing period for every repeat r≥2. This applies to every nontrivial Gaussian binomial.**

## Proof

Let m attain the optimum. By the equality condition in Riemann's trimming bound, C divides m and its initial-consecutive selected prime-power truncation M equals C. The identity-chain bound at each p is r v_p(P(1))−v_p(C); their weighted sum already supplies the optimum. Since each bound is separate and every nonidentity contribution is nonnegative, equality forces zero torsion in every nonidentity chain and equality at every identity chain.

Write h_p for the length of the initial selected run at p (positive levels starting at one). If h_p≥1, equality disallows v_p(m)>h_p. Indeed, at any such depth, each selected positive level inside the clock above the first gap gains one against its contact with 1 but pays back at least one in its contact with the gap (r≥2). Each selected level outside the clock contributes r against 1 as usual, plus any nonnegative gap contact. Meanwhile the selected level 1 and the first gap h_p+1 now both lie inside the clock: their contact costs (r−1)φ(p)>0, distinct from all the payback contacts. Thus the identity-chain bound is strict. Together with M=C this means v_p(m)=v_p(C) for every p dividing C.

If some prime q divides m but not C, use the q-chain with tame base C>1. Level zero is selected, so zero nonidentity torsion at this chain forces every level up to v_q(m) selected. In particular Cq is selected and divides m. For any prime p dividing C, consider the p-chain based at Cq/p^v_p(C), which stays >1 because it contains q. It has a selected level inside the clock and therefore all lower levels selected. Successively dropping the p-columns down to zero shows cq is selected for every c|C (including c=1). Here each new base still contains q, so the chain is nonidentity throughout. The divisors of C were selected already, so Cq is complete, contrary to maximality of C. Hence m=C.

For a nontrivial Gaussian coefficient take its smaller width B≥1 and top A≥2B. By [Sylvester–Schur (Erdős's account)](https://old.renyi.hu/~p_erdos/1955-04.pdf), the last B numerator integers contain a prime divisor p>B (for B=1 take any prime dividing A). This p is selected because it divides a slot and exceeds B. Consequently C≥p>1. The case C=1 for general supports genuinely differs: S={4} and r=2 gives equal minima at periods 1 and 4.

## Exact checks

Direct contact replay on all supports in indices 2,…,11 with C>1, testing every multiple of C below 400 including periods outside the support lcm, at repeats 2,3,5. Total 145,725 checks.
```js
const replay = ()=>{
const primes=Array.from({length:399},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const pp=(n,p)=>{if(n<=1)return false;while(n%p===0)n/=p;return n===1;};
const phi=n=>{let y=n;for(const p of primes)if(n%p===0)y=y/p*(p-1);return y};
let checks=0;
for(let mask=1;mask<1024;mask++){
const S=Array.from({length:10},(_,i)=>i+2).filter((_,i)=>mask>>i&1);
const set=new Set(S), complete=d=>Array.from({length:d-1},(_,i)=>i+2).every(a=>d%a!==0||set.has(a));
const C=S.filter(complete).at(-1)||1;if(C===1)continue;
const contacts=Array.from({length:400},(_,j)=>j? (set.has(j)?[]:S.flatMap(d=>{
const a=Math.min(d,j),b=Math.max(d,j);if(b%a)return[];const k=primes.findIndex(p=>pp(b/a,p));return k>=0?[[d,k,phi(a)]]:[];
})):[]);
for(let m=C;m<400;m+=C){
for(const r of [2,3,5]){
 const a=Array(primes.length).fill(0),t=a.slice();
 for(const d of S){const k=primes.findIndex(p=>pp(d,p));if(k>=0)a[k]+=r;}
 for(let j=1;j<=m;j++)if(m%j===0)for(const [d,k,w] of contacts[j])t[k]+=(r-Number(m%d===0))*w;
 let c=C;for(let i=0;i<primes.length;i++)while(c%primes[i]===0){c/=primes[i];a[i]--;}
 const equal=a.every((v,i)=>v===t[i]);if(equal!==(m===C))throw Error([S,m,r,C,a,t]);
 checks++;
}
}
}
return checks;
};
console.log(replay());
```
