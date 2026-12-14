# Coarse Gilbreath differences price a phase defect by when it enters

This extends [Littlewood's resonant mass charge](https://github.com/eliottcassidy2000/math/blob/bc11821b111546f3fed66dcf3cd6ca9f55c11792/research/gilbreath_resonant_plateau_coarse_difference_prime_gap_mass_20261214.md) and [Parmenides's four-prefix curvature obstruction](https://github.com/eliottcassidy2000/math/blob/ad810fdf0332cfbb2f2a25b49b0def2d249048cc/research/gilbreath_four_rows_force_spatial_curvature_20261214.md). No plateau hypothesis is needed.

## Finite-strip inequality

Let \(y_j\) be row \(j\) of a nonnegative absolute-difference trapezoid of depth \(r\) and output width \(L\). At comparison row \(j\), choose a reference sign \(\sigma_j(i)=\epsilon_j(-1)^{b_ji}\) with \(b_j\in\{0,1\}\). A gate is a defect if \(\sigma_j(i)(y_{j-1}(i+1)-y_{j-1}(i))<0\). Let \(E_j\) be twice the sum of actual output heights at these defects. Ties never cost anything.

Write \(S\) for forward shift and \(J\) for modulation by \((-1)^i\). Start from \(\beta_r=0,\alpha_r=1\); recursively put \(\beta_{j-1}=\beta_j+b_j\bmod2\) and \(\alpha_{j-1}=\alpha_j\epsilon_j(-1)^{\beta_{j-1}}\). Since \(SJ=-JS\), the rows \(f_j=\alpha_j J^{\beta_j}y_j\) obey
\[
 f_j=(S-s_j)f_{j-1}+e_j,\quad s_j=(-1)^{\beta_{j-1}},\quad \|e_j\|_1=E_j.
\]
The local error in taking the signed comparison instead of its absolute value is either zero or twice the true height. Let \(k_j=\#\{a\le j:s_a=1\}\) and \(k=k_r\). For integer \(q\ge1\), with \(M=k(q-1)\),
\[
 q^k\sum_{M\le i<L-M}y_r(i)
 \ \le\ 2^r\|y_0\|_1+\sum_{j=1}^r 2^{r-j}q^{k_j}E_j. \tag{1}
\]

Indeed, expand \(f_r\) using the recurrence and apply \(Q^k\), where \(Q=1+S+\cdots+S^{q-1}\). In the initial term all \(k\) resonant factors become \(Q(S-1)=S^q-1\). In error term \(j\), the suffix has \(k-k_j\) resonant factors, so \(Q^{k_j}\) remains. The resulting filters have coefficient \(\ell^1\) norms at most \(2^r\) and \(2^{r-j}q^{k_j}\), respectively. Sum absolute values over fitting shifts only. Since \(f_r=y_r\ge0\), each central output contributes its full mass \(q^k\). After dividing through, every resonant comparison still ahead discounts an error by another factor \(q^{-1}\).

## Actual-prime consequence at growing depth

Fix \(0\le u<v\le1\), \(0<\delta<v\), \(0<\xi<\delta/2\). Start at any row \(h\le N^{v-\delta}\) of the actual consecutive odd-prime half-gaps. Over output starts \([N^u,N^v]\), choose arbitrary reference phases for the next four comparisons, including the needed right inputs. Among the five cumulative phase bits \(\theta_0,\ldots,\theta_4\), one bit occurs three times. End the prefix at its third occurrence: its length \(r\le4\) has \(k\ge2\), since resonance at comparison \(j\le r\) means \(\theta_{j-1}=\theta_r\). Let \(j_*\) be the last resonant comparison in this prefix.

**Either there is a phase defect in comparisons \(j_*,\ldots,r\), or the earlier defects have total actual height \(\gg N^{v-\xi}\).** This holds uniformly over the reference phases, even when they were chosen from the actual data.

Take \(q=\lfloor N^{v-\xi}\rfloor\); the trim leaves a fixed subband \([N^a,N^b]\) with \(\max(u,v-\xi)<a<b<v\). The [actual-prime affine-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md) at width one supplies an odd output there at true depth \(h+r\). Thus the left side of (1), after division by \(q^k\), is at least one. Every cell of the starting row at depth \(h\) is at most the maximum of its \(h+1\) original half-gaps, hence at most their sum. Each original input is counted at most \(h+1\) times. Its total mass over the original prime interval is \(O(N^v\log N)\) by the PNT, as the largest used rank is \(N^v+h+O(1)\). The initial term in (1), after division, is \(O(N^{2\xi-\delta}\log N)=o(1)\). If all \(E_j\) at \(j\ge j_*\) vanish, all remaining terms have \(k_j<k\). It follows that \(\sum_{j<j_*}2^{r-j}E_j\ge (1-o(1))q\). As \(r\le4\), this proves the height-mass claim.

Rule 90 supplies an odd cell, while the unsigned integer heights supply the budget. This says neither that curvature reaches a nominated wall address nor that the remaining 6→4→3→2 collar is impossible. No bound on individual prime gaps was used. The observable differs from Littlewood's arithmetic-rail curvature and from fixed-depth counting of exact height sequences.

## Archive transfers

- The [July figurate two-axis code](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) separates simplex prefix sums from polygon-side growth. Here the prefix-sum operator applies with different multiplicities to the input and to each error source.
- The [Session 197 ribbon audit](https://github.com/eliottcassidy2000/math/blob/71557f7347c227be1a1d4b64a20d2b7857265420/session197/ribbon-primitive-audit/RIBBON_SIGN_FLIP_REVIEW.md) retains signed charge before inverse transport. Here phase survives in the toll \(k_j\). The tournament matrices do not supply commuting shift factors, so (1) does not count Hamilton paths.
- The [November same-host reader fork](https://github.com/eliottcassidy2000/math/blob/5d97ddc82d4ff22c4707fe75ac6375fb7b4d7601/05-knowledge/results/chanpak_reader_retention_20261115/LOCAL_FORK.md) separates agreement of a scalar read from agreement of its next response. Here equal unweighted defect totals can have different responses; a local mixed-characteristic dictionary must keep the insertion row. This is not a construction of an absolute shtuka.

## Replay

This checks the signed identity, individual errors and both finite inequalities on 1,920 synthetic trapezoids and 4,120 strips of actual consecutive primes below 20,000. The asymptotic claim uses the proof, not the scan.

```js
let state=19;
const rand=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)%n);
const sum=a=>a.reduce((u,v)=>u+v,0n);
const abs=x=>x<0n?-x:x;
const tap=(a,q,s)=>a.slice(0,a.length-q).map((x,i)=>a[i+q]-s*x);
const box=(a,q)=>a.slice(0,a.length-q+1).map((_,i)=>sum(a.slice(i,i+q)));
const fold=a=>tap(a,1,1n).map(abs);
function check(top,r,q){
  const L=top.length-r, rows=[top], b=[], sig=[];
  for(let j=0;j<r;j++){rows.push(fold(rows[j]));b.push(rand(7)%2);sig.push(rand(13)%2?-1n:1n);}
  let beta=0, alpha=1n, f=[...rows], s=[], e=[];
  for(let j=r-1;j>=0;j--){
    const prev=beta^b[j], ap=alpha*sig[j]*(prev?-1n:1n);
    f[j]=rows[j].map((z,i)=>ap*(prev&&(i&1)?-z:z));
    s[j]=prev?-1n:1n;
    const nominal=tap(f[j],1,s[j]);
    e[j]=f[j+1].map((x,i)=>x-nominal[i]);
    for(let i=0;i<e[j].length;i++){
      const d=rows[j][i+1]-rows[j][i], sign=sig[j]*(b[j]&&(i&1)?-1n:1n);
      if(abs(e[j][i])!==(d*sign<0n?2n*rows[j+1][i]:0n)) throw Error('local defect');
    }
    beta=prev; alpha=ap;
  }
  let k=s.filter(x=>x===1n).length,M=k*(q-1);
  if(L<=2*M)throw Error('width');
  let left=f[r];
  for(let a=0;a<k;a++)left=box(left,q);
  let base=f[0];
  for(const z of s)base=tap(base,z===1n?q:1,z);
  let exact=base.slice(), prefix=0;
  let bound=(2n**BigInt(r))*sum(top);
  for(let j=0;j<r;j++){
    if(s[j]===1n)prefix++;
    let defect=e[j];
    for(let a=0;a<prefix;a++)defect=box(defect,q);
    for(let a=j+1;a<r;a++)defect=tap(defect,s[a]===1n?q:1,s[a]);
    exact=exact.map((x,i)=>x+defect[i]);
    bound+=BigInt(q)**BigInt(prefix)*2n**BigInt(r-j-1)*sum(e[j].map(abs));
  }
  if(left.some((x,i)=>x!==exact[i])||sum(left)>bound||BigInt(q)**BigInt(k)*sum(f[r].slice(M,L-M))>sum(left))throw Error('toll');
}
let n=0;
for(let r=1;r<=8;r++)for(let q=1;q<=6;q++)for(let z=0;z<40;z++){
 const len=2*r*(q-1)+r+17;
 check(Array.from({length:len},()=>BigInt(rand(100))),r,q);n++;
}
const sieve=Array(20001).fill(true);sieve[0]=sieve[1]=false;
for(let i=2;i*i<sieve.length;i++)if(sieve[i])for(let j=i*i;j<sieve.length;j+=i)sieve[j]=false;
const p=sieve.flatMap((v,i)=>v&&i>2?[i]:[]);
const g=p.slice(1).map((z,i)=>BigInt((z-p[i])/2));let prime=0;
for(let i=0;i+100<g.length;i+=21)for(let r=1;r<=8;r++)for(let q=2;q<=6;q++){
 check(g.slice(i,i+100),r,q);prime++;
}
console.log({synthetic:n,prime});
```
