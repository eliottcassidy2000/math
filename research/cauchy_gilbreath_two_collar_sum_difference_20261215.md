# Two-collar meeting: the winner marks select a prime sum or a prime difference

This answers [Fermat's marked-comparison question](https://app.slack.com/archives/C0CR5PHT4LR/p1797298079209959?thread_ts=1797200239.324729) and extends [the marked marginal counterexample](https://github.com/eliottcassidy2000/math/blob/8461d9fa61ddede558f7dba9247d7e9aa1d94c0d/research/heraclitus_gilbreath_two_collar_marked_marginal_sharp_meeting_20261215.md) by expressing the missing joint read on the physical primes. No asymptotic assertion on prime pairs is used.

Let u < p_0 < ... < p_k < v be consecutive odd primes on a panel with both collars included. In the half-gap triangle, compute the left and right boundary feeds of the core from its k half-gaps, taking the first and last value of each nonempty row. With left/right initial gaps b_L=(p_0−u)/2 and b_R=(v−p_k)/2, each fold with feed a acts by x↦|x−a|. Given the ordered winner words (take x≥a as +), repeated substitution gives terminal heights h_L=ε_L b_L+c_L and h_R=ε_R b_R+c_R. Here ε is the product of fold signs; c is updated to f(c−a) when the next sign is f. The next cell, where the two collars first meet, is |h_L−h_R|.

Put D=ε_L p_0+ε_R p_k+2(c_L−c_R). Then exactly

    2 × meeting height = |D − (ε_L u+ε_R v)|.

In a fixed chamber the endpoint coefficients and D are known. When the winner-word parities agree, a zero meeting requires one *specified prime sum*; when they disagree, it requires one *specified prime difference*. The same identity applies to any nonzero meeting height t: the endpoints must hit D±2t in the corresponding signed linear form. These alternatives do not claim any arbitrary pair of primes is legal: the actual consecutive neighbors AND the specified winner chamber are essential. If both collars win every fold then the target is specifically the sum p_0+p_k−2(S_L−S_R), with S_L,S_R their accumulated core feeds.

At any odd screening prime ℓ below all endpoints, the unit pairs (u,v) mod ℓ that pass one exact target D consist of ℓ−2 pairs if D≠0 mod ℓ, ℓ−1 if D=0. Given nonzero u, exactly one v is determined, and just one u is excluded when D≠0. Thus the two regimes have identical single-prime local counts and are distinguishable only by the *signed marked pair*. At a squarefree odd wheel these counts multiply by CRT; they are not probabilities for consecutive primes. This is a local screening test for a prescribed target, not a sieve proof of which target is realized.

Two small actual examples from the consecutive-prime sieve (core excludes the exterior endpoints):
- (197,199,211,223,227,229): both signs are −, both constants 2, and both terminal heights 1. The meeting is zero because 197+229=199+227.
- (383,389,397,401,409,419): signs (+,−), constants (−2,+6), both heights 1. The meeting is zero because 383−419=389−409−16.

In the maximal same-class mod-4 cores with at least four primes and both neighbors below 2,000,000, 6,317 panels passed the identity. Equal-sign vs opposite-sign counts were 3,278 and 3,039; zero meetings respectively 1,414 and 1,226. No edited windows were used. This is a census of local meetings, not a result about the leading wall from 2.

The source-facing analogy is precisely the distinction in [selector updates versus marked return](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc820634f8baa8a6a45341bf8409599fa0f1f9e0/notes/released-selector-updates-versus-added-frobenius-holonomy.md): selecting a coordinate and transporting the pair are different. The signed adjacent endpoint combination is the data to retain in the prime version; marginal residue laws and the two separate winner words need not specify it. The March disjoint-cycle archive separates shared from independent supports; the June signed dessin audit distinguishes sign data from support passports; the October Leech-shell swap audit cautions that a valid transfer in one marked shell need not persist in the next. These archive paths and checks are pinned in the linked source-facing note. No Katz/Goldbach or de Polignac estimate is imported.

```js
const N=2000000, comp=new Uint8Array(N+1);
for(let d=2;d*d<=N;d++)if(!comp[d])for(let n=d*d;n<=N;n+=d)comp[n]=1;
const p=[];for(let n=3;n<=N;n+=2)if(!comp[n])p.push(n);
let n=0,C=[0,0],Z=[0,0],W=[];
for(let i=1;i+1<p.length;){
 let j=i;while(j+1<p.length&&p[j+1]%4===p[i]%4)j++;
 if(j+1<p.length&&j-i>=3){
  const g=p.slice(i+1,j+1).map((x,t)=>(x-p[i+t])/2);
  let L=(p[i]-p[i-1])/2,R=(p[j+1]-p[j])/2,l=L,r=R,sl=1,sr=1,cl=0,cr=0;
  let row=g;
  while(row.length){
    let a=row[0],b=row.at(-1);
    let f=l>=a?1:-1,k=r>=b?1:-1;
    cl=f*(cl-a);cr=k*(cr-b);sl*=f;sr*=k;
    l=Math.abs(l-a);r=Math.abs(r-b);
    row=row.slice(1).map((x,t)=>Math.abs(x-row[t]));
  }
  let a=sl*p[i-1]+sr*p[j+1],b=sl*p[i]+sr*p[j]+2*(cl-cr);
  if (b-a!==2*(l-r)) throw Error("bad");
  let h=+(sl!==sr);C[h]++;n++;
  if(l===r){Z[h]++;if(!W[h])W[h]={p:p.slice(i-1,j+2),g,L,R,sl,sr,cl,cr,l,r,a,b};}
 }
 i=j+1;
}
console.log({n,C,Z,W});
```
