# Span 222: exact common-wheel full compositeness cutoff

**Finite exact, not a prime cube.** For the [two minimum-span four-switch ramps](https://github.com/eliottcassidy2000/math/blob/81637f2d0f668b0962b44d2305824de877351b2a/research/hadamard-gilbreath-four-switch-two-baseline-span222.md), fix the common phase modulo 30030, but permit additional prime guards to vary independently by word. Every unwanted even offset must be covered by one legal residue at a prime at most the cutoff. The least cutoff that works for all sixteen words is **83**, attained at exactly four of the twelve directed phases:

| Chart | Optimal phase modulo 30030 |
|---|---|
| Forward: 12/18 pairs, bridge 12,18,24, then 24/30 pairs | 23519, 25829 |
| Reverse | 6289, 3979 |

Every forward phase fails already on word zero at cap 79. At cap 83, four phases fail on word zero while the other two cover every word. The latter leave 31 and 30 uncovered even sites per mask after the fixed wheel, respectively. Reflection sends offset x to 222−x and phase r to −222−r modulo 30030, preserving divisibility and reversing the word order with suitable bit flips, so no reverse-phase test is omitted.

This fills the next full-guard question from the [three-switch synchronized phase comparison](https://github.com/eliottcassidy2000/math/blob/55da8d1a890cde21b481539d960bde54a41b22c6/research/littlewood-gilbreath-mod30030-three-variable-guard-frontier.md) and [atlas full-fence mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/a565f6230f98871d4c0ca52d723488816a0f0f50/abstract-concepts/gilbreath-actual-prime-shared-wheel-full-fence-cutoffs.md). The extension uses the named overlap/bipartite matching idea rather than counting holes: at each prime p a residue may cover several still-uncovered sites, but only one residue is allowed. The remaining singleton guards are a bipartite matching. The [older rank-seven knight-tour archive](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md) is a useful analogous warning to retain named overlap.

## Exact algorithm

Process the primes that can cover multiple sites in decreasing order of their maximum possible saving. At each either skip it, or choose any legal residue covering at least two currently uncovered sites. Once the number of uncovered sites is at most the number of unused primes, test for a matching of those sites into unused primes that admit legal covering residues. If this succeeds, the matching constructs the remaining guards. If it fails, continue exploring multi-hit choices. A branch can be discarded if its uncovered count exceeds unused primes plus all remaining maximum multi-hit savings.

Completeness: follow any valid guard assignment in the fixed processing order. Use its chosen residue if it covers at least two currently uncovered sites; otherwise skip. At the end, each skipped prime's original residue covers at most one remaining site, since the uncovered set only decreases. Hence those primes provide a singleton matching. The savings bound cannot prune this branch: each unprocessed multi-hit prime covers at most one plus its stated maximum saving, and all previously skipped primes in the followed assignment cover at most one. The same argument shows why it is safe to finish with matching even before processing all multi-hit primes.

CRT then produces infinitely many integer starts with every omitted site composite (take starts above all guards); it does **not** prove that the designated sites are simultaneously prime. The shared phase is not a requirement that all further guards be shared. A synchronized four-variable bank is a separate problem.

## Executable replay

```js
const P=[];for(let p=2;p<=250;p++)if(P.every(q=>p%q))P.push(p);
const ph=[3499,5809,8119,23519,25829,28139];
function setup(r,w,cap){const g=[12+6*(w&1),18-6*(w&1),12+6*(w>>1&1),18-6*(w>>1&1),12,18,24,24+6*(w>>2&1),30-6*(w>>2&1),24+6*(w>>3&1),30-6*(w>>3&1)];
let K=[0];for(let x of g)K.push(K.at(-1)+x);
let H=Array.from({length:112},(_,i)=>2*i).filter(x=>!K.includes(x)&&P.filter(p=>p<=13).every(p=>(r+x)%p));
let ps=P.filter(p=>p>13&&p<=cap),opts=ps.map(p=>[...new Set(H.map(x=>x%p))].filter(v=>K.every(x=>x%p!==v)).map(v=>[v,H.reduce((m,x,i)=>x%p===v?m|(1n<<BigInt(i)):m,0n)]));
return {K,H,ps,opts};}
function cover(r,w,cap){let {H,ps,opts}=setup(r,w,cap),N=H.length,Q=(1n<<BigInt(N))-1n,pc=n=>{let c=0;for(;n;n&=n-1n)c++;return c;};
let multi=opts.map(a=>a.filter(([v,m])=>m&(m-1n))),nodes=0;
const singles=opts.map(a=>a.reduce((m,[v,x])=>m|x,0n)),ub=multi.map(a=>Math.max(0,...a.map(([v,m])=>pc(m)-1))),order=ps.map((_,i)=>i).filter(i=>ub[i]).sort((a,b)=>ub[b]-ub[a]);
let remainder=Array(order.length+1).fill(0);for(let j=order.length-1;j>=0;j--)remainder[j]=remainder[j+1]+ub[order[j]];
function match(S,used){let a=new Int32Array(ps.length).fill(-1);function aug(i,seen){for(let k=0;k<ps.length;k++)if(!(used>>BigInt(k)&1n)&&!seen[k]&&(singles[k]>>BigInt(i)&1n)){seen[k]=1;if(a[k]<0||aug(a[k],seen)){a[k]=i;return true;}}return false;}
for(let i=0;i<N;i++)if(S>>BigInt(i)&1n&&!aug(i,new Uint8Array(ps.length)))return null;
return [...a].flatMap((i,j)=>i<0?[]:[[ps[j],H[i]%ps[j]]]);}
function go(j,S,used,nu,taken){nodes++;let n=pc(S);if(n>ps.length-nu+remainder[j])return null;if(n<=ps.length-nu){let a=match(S,used);if(a)return [...taken,...a];}
if(j===order.length)return null;
let k=order[j];for(let [v,m] of multi[k]){let u=m&S;if(u&(u-1n)){let a=go(j+1,S&~m,used|(1n<<BigInt(k)),nu+1,[...taken,[ps[k],v]]);if(a)return a;}}
return go(j+1,S,used,nu,taken);}
let a=go(0,Q,0n,0,[]);return {a,nodes,holes:N};}

let good=[];
for(let r of ph){
 let old=cover(r,0,79);if(old.a)throw Error(["cap79",r]);
 let all=true;
 for(let w=0;w<16;w++){
  let q=cover(r,w,83);
  if(!q.a){all=false;if(w!==0)throw Error(["unexpected first failure",r,w]);break;}
  let {H,K}=setup(r,w,83);
  if(new Set(q.a.map(x=>x[0])).size!==q.a.length ||
     q.a.some(([p,v])=>K.some(k=>k%p===v)) ||
     H.some(h=>!q.a.some(([p,v])=>h%p===v)))throw Error("bad witness");
 }
 if(all)good.push(r);
}
if(good.join()!=="23519,25829")throw Error(good);
console.log(good);
```
