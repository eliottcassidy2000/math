# Hot prime-gap ribs can cancel at their first meeting

The [growing hot-rib theorem](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md) bounds two marked boundary diagonals from below up to their meeting. This note separates that result from what happens at the meeting. We use the **half-gaps** of odd primes, without subtracting one, so there is no base-row ambiguity; subtracting one from every half-gap does not change any positive-depth row.

## A sign-free first-meeting test

Suppose a maximal run contains k consecutive primes all equal to a modulo 2m. Let P and Q be the actual exterior primes. Set \(x=(p_{\rm first}-P)/2\), \(y=(Q-p_{\rm last})/2\); all k−1 interior half-gaps are multiples of m. In the row before the first seam, the two remaining rib values are congruent to ±x and ±y modulo m, with no assumption on the signs of the folds. Therefore the first seam height is at least
\[
 d=\min(\|x+y\|_m,\|x-y\|_m),
 \qquad \|u\|_m=\min_{v\in m\mathbb{Z}}|u-v|.
\]
For any height budget H, a seam of height at most H requires at least one of the exterior reads \(Q-P\) and \(P+Q-2a\) to lie within \(2H\) of \(2m\mathbb Z\). These are, respectively, equality and reflection of the two external residue marks when H=0. A run being maximal imposes neither inequality. The residue test is sufficient to certify a hot seam, not sufficient to certify cancellation when both arms are folded.

**Actual primes on both sides of the test.** In class 7 modulo 30, the consecutive primes 140551, 140557, 140587, 140593 have half-gaps (3,15,3). The two ribs have heights (3,3), then (12,12), and the first seam is 0. By contrast the consecutive primes 27361, 27367, 27397, 27407 give (3,15,5), then (12,10), then 2. Here d=2 certifies the hot seam exactly. Both are maximal class-7 runs of length two with each rib above 1 before meeting. In the finite sieve below two million, the same residue class has 532 maximal length-two runs, 45 with zero seam and 285 certified above 1 by d. These counts are not asymptotics.

## Conditional sharp limitation: any seam height after any prescribed depth

Assume Dickson's prime-tuples conjecture for finite systems of admissible linear forms, as formulated in the introduction of [Maynard, Dense clusters of primes in subsets](https://arxiv.org/abs/1405.2593). For any integers \(H\ge1,k\ge2,S\ge0\), there are infinitely many maximal runs of k same-class consecutive primes (for a suitable one fixed modulus) whose marked ribs are above H at each of the depths \(0,\ldots,k-1\), but whose first seam has height **exactly S**.

To construct the form, let \(m\) contain all odd primes up to \(\max(2H+1,k+2)\), as well as one larger prime \(\ell\ge5\), with no repeated factors. Choose a odd, \(a\equiv1\) at the small primes and \(a\equiv2\bmod\ell\). This is the [isolated phase in the prime-rib proof](https://github.com/eliottcassidy2000/math/blob/0cf89a8c467cb316d9a51b5f9325802700cf0791/research/gilbreath_actual_prime_ribs_isolated_unit_phase_20261214.md): \(a+2j\) is a nonunit for \(0<|j|\le H\), using a prime factor of \(1+2j\) except at \(j=-1\), where \(\ell\) applies.

Choose an integer \(B>m+H\) such that \(a-2B\) and \(a+2(B+S)\) are units modulo 2m, and \(B,B+S\) are nonzero modulo \(\ell\). At each odd prime of m the first requirement excludes at most two residue choices for B. At the extra prime \(\ell\) the second excludes at most two more. The Chinese remainder theorem gives B, and increasing by multiples of m gives the lower bound. Now mark the desired shifts
\[
   -2B,\quad 0,\quad 2m,\ldots,2m(k-1),\quad 2m(k-1)+2(B+S)
\]
from a translate \(n\equiv a\bmod 2m\). To make these exactly consecutive, for each unwanted integer shift inside their finite span impose a separate congruence making that translate composite, using a different prime larger than the span. No chosen shift is killed by any of these extra congruences: the difference between shifts is nonzero and smaller than that auxiliary prime. The resulting linear forms are admissible. At primes dividing the new period no chosen form vanishes by construction; every other prime exceeds k+2, the number of chosen forms, so some residue survives. Dickson provides arbitrarily large translates that make the chosen positions prime and all unwanted positions composite. The two outside residues differ from a modulo \(\ell\), so the k-prime run is maximal.

The half-gap tape is
\[
 (B,\ \underbrace{m,\ldots,m}_{k-1},\ B+S).
\]
After one step it is \((B-m,0,\ldots,0,B+S-m)\), and both ends remain unchanged until their first meeting. Their heights exceed H throughout and the seam is S. This construction is conditional; the two explicit four-prime examples above are unconditional. It shows that no implication from *two hot ribs before the seam* to *a hot seam* can be legitimate even for admissible consecutive-prime templates. A genuine crossing argument must keep the exterior comparison or prove a new arithmetic constraint on how the wall attaches to these runs. For a complementary result that does not require a hot seam, see the [near-cap excision argument](https://github.com/eliottcassidy2000/math/blob/65b44eb8db9eb925ac12493a3b52c62600eb57fe/research/gilbreath_prime_run_near_cap_excision_20261214.md).

The atlas's [marked midpoint/death clock](https://github.com/eliottcassidy2000/abstract-structures/blob/0efbef7c7d8a0d2d5f28877148ee00bc9cc05e34/abstract-concepts/gilbreath-periodic-marked-death-clocks.md) retains which folds act on a persistent pair. Here the marked comparison is the two outside residues up to sign; keeping just the two rib height lower bounds discards it. No inference about the full Gilbreath conjecture follows.

## Finite replay

The sieve keeps complete maximal runs whose two exterior primes lie in its window, then checks the residue lower bound on every first seam.

```js
function data(N,q,a,H){
 const sv=new Uint8Array(N+1),p=[];
 for(let x=2;x<=N;x++)if(!sv[x]){if(x>q)p.push(x);if(x*x<=N)for(let y=x*x;y<=N;y+=x)sv[y]=1;}
 const red=(b,m)=>((b%m)+m)%m, dist=(b,m)=>{const r=red(b,m);return Math.min(r,m-r);};
 let hist={},cold=null,hot=null,longCold=null,longHot=null,density=[];
 for(let i=1;i+1<p.length;i++)if(p[i]%q===a&&p[i-1]%q!==a){
  let j=i+1;while(j<p.length&&p[j]%q===a)j++;
  if(j===p.length)break;
  const k=j-i,row=p.slice(i-1,j+1),m=q/2;
  let v=row.slice(1).map((x,a)=>(x-row[a])/2), l=v[0],r=v.at(-1);
  const d=Math.min(dist(l+r,m),dist(l-r,m));
  const boundary=[];
  for(let dep=0;dep<=k;dep++){
    if(dep===k){if(v[0]<d)throw Error("seam bound");break;}
    if(v[0]<=H||v.at(-1)<=H)throw Error("rib failed");
    boundary.push([v[0],v.at(-1)]);
    v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
  }
  const apex=v[0];let z=hist[k]??={n:0,zero:0,cold:0,forcedHot:0};z.n++;if(apex===0)z.zero++;if(apex<=H)z.cold++;if(d>H)z.forcedHot++;
  if(apex===0&&k>=2){const o={row,boundary,apex,k,d};cold??=o;if(!longCold||k>longCold.k)longCold=o;}
  if(d>H&&k>=2){const o={row,boundary,apex,k,d};hot??=o;if(!longHot||k>longHot.k)longHot=o;}
  i=j-1;
 }
 return {N,q,a,H,hist,cold,hot,longCold,longHot};
}
console.log(data(2e6,30,7,1));
console.log(data(2e6,210,121,2));
```
