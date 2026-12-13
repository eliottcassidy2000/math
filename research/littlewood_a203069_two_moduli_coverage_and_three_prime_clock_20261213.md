# Two moduli prove coverage; a third reproduces the displacement budget in a different sequence

In [A203069](https://oeis.org/A203069), start at $1$, then choose the least unused positive integer of opposite parity whose sum with the predecessor is composite. The discussion reported sharp bounds eight on displacement and eleven on consecutive jumps. Here is an exact number-theoretic distinction: coverage needs only two residue families, while the same displacement and jump budgets already occur in a **different, eventually periodic modular model**. Those budgets alone do not identify the actual prime-sensitive sequence.

## Coverage survives arbitrary behavior off two coprime witness moduli

Fix two coprime odd integers $r,s>1$. Give opposite-parity pairs any rule that permits all sums that are multiples of $r$ larger than $r$, and all sums that are multiples of $s$ larger than $s$. It may permit any additional pairs. Greedily take the least unused permitted next term. It never stops, since any predecessor has infinitely many still-available neighbors in the permitted residue family of $r$.

Suppose a positive integer $m$ is never visited. For either witness modulus $d\in\{r,s\}$, only finitely many visited terms $x$ of the opposite parity can satisfy $x\equiv-m\bmod d$: if sufficiently large such an $x$ were used, $m$ would be an available permitted successor, so the chosen successor would be at most $m$. A nonrepeating process can do that only finitely often.

Using $d=s$, choose a never-visited opposite-parity integer $b_j$ in every class $j\bmod r$, all congruent to $-m\bmod s$. This is possible by CRT including the parity restriction, since $r,s$ are odd and coprime and all but finitely many such $x$ are omitted. Applying the same exclusion to each $b_j$ with $d=r$ shows that eventually no visited term of the original parity can occur in any class modulo $r$. Alternation contradicts that. For A203069 use $r=3,s=5$. The argument needs neither prime density nor a displacement bound, and is robust under arbitrary additional allowed moves (or changing finitely many permitted sums).

## Exact restricted clocks

Now permit **only** sums divisible by and larger than some member of a fixed witness set, rather than every odd composite. The whole future can be certified after a finite exact replay; the following are bounds for these restricted variants, not for the full OEIS sequence.

| Witness set | Repeated-state stages | Certified additive period | Maximum displacement | Maximum jump |
|---|---:|---:|---:|---:|
| 3, 5 | 35, 50 | 15 | 10 | 11 |
| 3, 7 | 20, 104 | 84 | 12 | 15 |
| 5, 7 | 120, 155 | 35 | 14 | 17 |
| 3, 5, 7 | 34, 139 | 105 | 8 | 11 |

The exact state after stage $n$ is the least unused integer $\ell$, the predecessor, and the finite set of used integers above $\ell$. Normalize the last two by subtracting $\ell$ and record $\ell$ modulo the product of the witness moduli. Once $\ell$ exceeds those moduli, a state repeat forces all future choices to translate by the difference of the frontiers: witness divisibility and opposite parity are preserved under that common shift. The stage count equals $\ell-1$ plus the size of the normalized used set, so the same shift is also the difference in stage numbers. Both displacement and jump therefore repeat. For example, in the three-witness variant the first extremal jump is $2\to13$ at steps four and five, and $13-5=8$. The repeated-state cycle has 66 displaced positions out of 105. Adding the other composites need not preserve that orbit or its bounds.

Here is the short exact replay of the state-repeat certificates. It records full states, not a match of several observed output blocks.

```js
const run = D=>{
 const mod=D.reduce((a,b)=>a*b,1), biggest=Math.max(...D);
 let prev=1,n=1,lo=2,U=new Set(),seen=new Map(),moves=[],maxD=0,maxJ=0,dW=[],jW=[];
 while(n<1e6){
  const key=[lo%mod,prev-lo,[...U].map(x=>x-lo).sort((a,b)=>a-b).join(',')].join('|');
  if(lo>biggest&&seen.has(key)){const [start,base]=seen.get(key),cycle=moves.slice(start-1);return {D,start,repeat:n,period:n-start,translation:lo-base,maxD,maxJ,dW,jW,cycleLen:cycle.length,cycleDisplaced:cycle.filter(r=>r[1]!==r[0]).length};}
  if(lo>biggest)seen.set(key,[n,lo]);
  let x=lo+(lo%2===prev%2?1:0);while(U.has(x)||!D.some(d=>prev+x>d&&(prev+x)%d===0))x+=2;
  U.add(x);while(U.delete(lo))lo++;n++;
  if(Math.abs(x-n)>maxD){maxD=Math.abs(x-n);dW=[n,x];}if(Math.abs(x-prev)>maxJ){maxJ=Math.abs(x-prev);jW=[n-1,prev,x];}
  moves.push([n,x]);prev=x;
 }
 throw Error('no period');
};
const checks = [
  [[3,5],35,15,10,11],[[3,7],20,84,12,15],
  [[5,7],120,35,14,17],[[3,5,7],34,105,8,11]
];
for (const [D,start,period,maxD,maxJ] of checks) {
  const r=run(D);
  if(r.start!==start || r.period!==period || r.translation!==period ||
     r.maxD!==maxD || r.maxJ!==maxJ) throw Error(JSON.stringify(r));
  console.log(r);
}
```

## What transfers to the seam

The useful comparison is **coverage versus a constrained local defect**, not the numerals eight and eleven. CRT rules out a globally missing residue through local successor constraints; it does not control the shape of the missed frontier along the way. For the [64-row seam proof](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md), each small local half likewise carried an error count, but the new step was to control its *shape*: the eight-clique forces a bounded partition defect and any exceptional row exceeds the local budget. That is what eliminates both 52- and 54-error halves and determines the global minimum. No numerical displacement bound for the arithmetic sequence is used as a premise in the seam theorem.


## An exact bridge: order the optimal seam masks by the arithmetic sequence

The [64-row equality classification](https://github.com/eliottcassidy2000/math/blob/aaffb30873fb7a965554e4e2f2fcf68eab06b86f/research/additive_seam_exact_64_optimal_mask_rigidity.md) says every optimal mask has the 224 bad pairs within cosets of a three-dimensional binary subspace $U$. Thus for every nonzero direction $d$, calculate its span $w(d)=\max_x|\mathrm{pos}(x)-\mathrm{pos}(x+d)|$ for the arithmetic ordering. The width of the optimal mask for $U$ is simply $\max_{d\in U-\{0\}} w(d)$. There are 1,395 such $U$, so no optimization over arbitrary covectors is necessary. Here the order on the 64 addresses is obtained by retaining the values 1 to 64 in the greedy sequence, then subtracting one.

The actual A203069 ordering has two narrowest optimal masks of width 17. The three-witness $\{3,5,7\}$ ordering has the same two narrowest masks, but their **whole bandwidth spectra differ**: 20 actual-order optimal masks have bandwidth exactly 30, compared with eight in the periodic model. Thus even the same displacement bound, jump bound and smallest optimal-mask bandwidth do not determine the spectrum of the joint read. With only $\{3,5\}$ witnesses, the narrowest optimal masks already require width 19. This extends [the earlier finite bandwidth calculations](https://github.com/eliottcassidy2000/translations/blob/721ce862ee7df251917ab0f81f068ae8b10f18b5/additive-seam/a203069-bandwidth-barrier.md) to all optimal masks by using the sharp equality theorem.

```js
const spectrum = (n=64,D=null)=>{
 const isC=x=>{if(!(x&1))return false;if(D)return D.some(d=>x>d&&x%d===0);for(let d=3;d*d<=x;d+=2)if(x%d===0)return true;return false;}, used=new Set([1]),ord=[0];let x=1;
 while(ord.length<n){let y=1;while(used.has(y)||!isC(x+y))y++;used.add(y);if(y<=n)ord.push(y-1);x=y;}
 const pos=[];ord.forEach((x,i)=>pos[x]=i);
 const width=Array.from({length:n},(_,d)=>Math.max(...ord.map(x=>Math.abs(pos[x]-pos[x^d]))));
 const U=new Map(), hist={};for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const S=[a,b,a^b,c,a^c,b^c,a^b^c].sort((x,y)=>x-y);
  if(S.includes(0)||new Set(S).size!==7)continue;const k=S.join();
  if(U.has(k))continue;const w=Math.max(...S.map(d=>width[d]));U.set(k,w);hist[w]=(hist[w]||0)+1;
 }
 return {ord,width,hist,subspaces:U.size,minimum:Math.min(...U.values()),minima:[...U].filter(([,v])=>v===Math.min(...U.values())).map(([k])=>k)};
};
const actual=spectrum(), wheel=spectrum(64,[3,5,7]), pair=spectrum(64,[3,5]);
if(actual.subspaces!==1395 || actual.minimum!==17 || wheel.minimum!==17 ||
   actual.minima.join("|")!==wheel.minima.join("|") || actual.hist[30]!==20 ||
   wheel.hist[30]!==8 || pair.minimum!==19) throw Error("band spectrum");
console.log(actual.hist,wheel.hist,pair.hist);
```
