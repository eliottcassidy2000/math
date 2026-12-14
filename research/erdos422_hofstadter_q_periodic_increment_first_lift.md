# A first-lift obstruction to periodic Hofstadter Q increments

[Erdős #422](https://www.erdosproblems.com/422) asks whether Hofstadter Q omits infinitely many positive integers, assuming its recursion survives. This note rules out eventual increment periods 1 through 13 for any positive indefinitely legal tail of that recurrence, with no amplitude bound on the oscillations. It does not settle global legality, omissions, or periods above the certified range.

## The slope is forced before the residue search

If the increments repeat with period (p), then (Q(n)=cn+O(1)) for a rational average (c). Positivity and strict backward lookup give (0 ≤  c ≤ 1). At (c=0), both parent indices tend to infinity and a positive integer lower limit (m) would give (m ≥ 2m). At (c=1), both parent indices lie in a fixed finite prefix and hence produce a bounded output, again impossible. Otherwise each parent is ((1-c)n+O(1)); comparing slopes gives (c=2c(1-c)), hence (c=1/2). In particular (p) must be even and (z(n)=2Q(n)-n) is integer, of parity (n), and (p)-periodic.

Let (i=n mod p), (x=z(n-1)), (y=z(n-2)) and let (a=(n+1-x)/2), (b=(n+2-y)/2) be the marked parent addresses. The exact equation is
$
2(z_i-z_a-z_b)+x+y=3.
$
There are (2p) row phases: shifting (n) by (p) fixes the output labels but moves both parent residues by (p/2). This carry is essential; checking one period alone does not certify a tail.

## Residues fix the addresses, but the first lift still has a cycle obstruction

Set (z_i=r_i+2p k_i) with (0 ≤  r_i<2p), (r_i ≡  i mod 2). Replacing (z) by (r) fixes (a,b) modulo (p) exactly, even if the true values were arbitrarily large. On the first (p) phases enforce the displayed equation modulo (2p). Write
$
B_n=3-2(r_i-r_a-r_b)-r_{i-1}-r_{i-2}.
$
Then (B_n) is divisible by (2p). If (c=a+p/2,d=b+p/2) denote the paired parent residues, the lift at the two phases must agree modulo 2: this says (r_a+r_b-r_c-r_d ≡ 0 mod {2p}). Indeed, after subtracting the residue equation and dividing by (2p), the unknown parity terms are only (k_{i-1}+k_{i-2}); every other coefficient is even. Finally, the right sides (B_n/(2p)) must have even sum on a whole period, since each (k_i) occurs twice. The paired-phase equality and that even-sum condition are jointly sufficient for the *first parity lift*, not for an integral tail.

This gives an amplitude-free finite decision procedure for any fixed even period: choose the residues, then solve the resulting integer linear system in the (k_i) exactly. Conversely, if the full integer system is solvable, the formula gives a positive suffix satisfying the recurrence at every sufficiently late index (not necessarily a continuation from 1,1). In periods 2, 4, 6 and 8, an unpruned check finds respectively 4, 16, 256 and 384 charts passing the base congruence at all phases, and no first lift. Thus the rejection is not just lack of modulo candidates.

The [stopped parent-drift card](https://github.com/eliottcassidy2000/abstract-structures/blob/b9b0fc7ffa11abdd45d6b9ba42f1d5e99e10eddf/abstract-concepts/gauss-stopped-parent-drift-sparse-jump-cost.md) suggested retaining both marked addresses. The [older k-nacci norm gate](https://github.com/eliottcassidy2000/math/blob/426e639fe7b37973048299f9fa7171f81e2fb6f6/05-knowledge/results/session127_gsma_norm_collapse_20261031/gsma/INHERITANCE_AND_KERNEL.md) is an independent example where rational formulas obscure an integral obstruction; its norm theorem is not being transferred. The phase barrier is analogous to a fixed collection of compatible wheel lifts, not a statement about prime gaps. [Pinn's numerical study](https://arxiv.org/abs/chao-dyn/9803012) concerns generational fluctuation, not a periodic model verified on the actual Q sequence.

## Exhaustion replay

A partial assignment fixes a row's parent residues only when both predecessor residues are assigned. For such a row use two linear congruences: its base congruence, and its paired lift. Combining coefficients handles coincident parent addresses. If just one residue remains unknown in a constraint, filter its domain; if more remain, defer the constraint. Every recorded exclusion is therefore necessary. At a complete assignment test also the cycle parity. The exact numbers of search nodes at even periods 2, 4, 6, 8, 10 and 12 are 7, 81, 723, 10,276, 117,138 and 1,960,324. No first lift survives.

```js
function search(p,lim=5e6){
 const M=2*p,z=new Int16Array(p).fill(-1),mask=(1<<p)-1,m=x=>((x%p)+p)%p;
 let nodes=0,solution=null,limit=false;
 const coef=new Int16Array(p);
 function dfs(k){
  nodes++;if(nodes>lim){limit=true;return;}
  const dom=new Int32Array(p).fill(mask);
  for(let n=0;n<p;n++){
   const x=z[m(n-1)],y=z[m(n-2)];if(x<0||y<0)continue;
   const a=m((n+1-x)/2),b=m((n+2-y)/2),c=m(a+p/2),d=m(b+p/2),rhs=(3-x-y)/2;
   for(const [bound,rs,vs] of [[p,rhs,[[n,1],[a,-1],[b,-1]]],[M,0,[[a,1],[b,1],[c,-1],[d,-1]]]]){
    coef.fill(0);for(const [j,v] of vs)coef[j]+=v;
    let left=rs,t=-1,count=0;
    for(let j=0;j<p;j++)if(coef[j]){if(z[j]>=0)left-=coef[j]*z[j];else{t=j;if(++count>1)break;}}
    if(!count&&left%bound!==0)return;
    if(count===1){
     let valid=0,d=dom[t];
     while(d){const j=31-Math.clz32(d&-d);d&=d-1;if((coef[t]*(2*j+t%2)-left)%bound===0)valid|=1<<j;}
     if(!valid)return;dom[t]=valid;
    }
   }
  }
  if(k===p){
   let s=0;for(let n=0;n<p;n++){const x=z[m(n-1)],y=z[m(n-2)],a=m((n+1-x)/2),b=m((n+2-y)/2);s^=((3-2*(z[n]-z[a]-z[b])-x-y)/M)&1;}
   if(!s)solution=Array.from(z);return;
  }
  let j=-1,best=p+1;
  for(let i=0;i<p;i++)if(z[i]<0){let w=dom[i],s=0;while(w){w&=w-1;s++;}if(s<best){best=s;j=i;}}
  let d=dom[j];while(d){const t=31-Math.clz32(d&-d);d&=d-1;z[j]=2*t+j%2;dfs(k+1);z[j]=-1;if(solution||limit)return;}
 }
 dfs(0);return {p,nodes,solution,limit};
}
const cases=[[2,7],[4,81],[6,723],[8,10276],[10,117138],[12,1960324]];
for(const [p,n] of cases){
  const a=search(p,2e6);
  if(a.nodes!==n||a.solution!==null||a.limit)throw Error(JSON.stringify(a));
  console.log(p,a.nodes);
}
```
