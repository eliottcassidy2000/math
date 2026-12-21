# Odd Moore support at least 90, with a forced pentagonal boundary

Condition on the existence of a degree-57 Moore graph. Extend [Hardy's 89-site replay](https://github.com/eliottcassidy2000/math/blob/4923b8a427af62f4755341dc9124ff2d431181d1/research/hardy-moore-odd-prime-support-at-least-89.md) using the same named slots as the [coefficient-pair atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/245f7ab3326c90b2d8a1343afaeebbbab0e1b010/concepts/marked-path-jet-comparison/moore-odd-eigenleg-85-variance-and-triple-cost.md). In prime characteristic at least five, either eigenleg has weight at least 90. In characteristic at least seven the lower bound is 91. A weight-90 possibility is forced into two 45-site shores with coefficients ±a, each inducing a union of cycles, with monochromatic exterior five-input blocks. No existence claim.

## The leaf test and the short replay

Use K=115−s. The exact inside-slot excess E(v) is the sum of d(w)−1 over support neighbors. If c(v) counts exact opposite partners, the singleton budget gives d(v)−E(v)≥K−c(v). In particular v has at least K−c(v) leaf neighbors, since each non-leaf inside neighbor costs at least one in E(v). A leaf w of v needs c(w)≥K−2+d(v)≥2K−2−c(v), by the same inequality at w. For an outsider of the largest opposite pair, c(v)≤L−1. If L−1<K there is a leaf, and the global maximum coefficient class is at least 2K−2−(L−1). The largest class a in the largest *pair* is not automatically the largest individual class. The test on a is valid here when L is smaller than the required threshold; otherwise we make no such rejection.

Adding this one guard to Hardy's test eliminates both weight-89 survivors and gives (a,b,L)=(47,41,2),(48,41,1),(45,45,0) at weight 90. The final guard below explicitly checks the outsider exception just described.
```js
for(let s=76;s<=90;s++){
  let keep=[];
  for(let M=2*(114-s);M<=s;M++){
    let L=s-M,K=115-s,P=2*Math.floor(L*L/4);
    for(let a=Math.ceil(M/2);a<=M;a++){
      let b=M-a,D=s*(s-114)+2*a*b+P;
      let f=c=>Math.max(0,85-c-Math.floor((s+L)/2),
                         Math.ceil((229-s)/3)-c-L-1);
      let T=D-a*f(b)**2-b*f(a)**2;
      if(T<0)continue;
      let J=L*(114-s)-P, A=(170-s-L)*M-4*a*b-2*L,
          B=(225-s-3*L)*M-6*a*b-3*L;
      if((A>0&&A*A>4*L*T)||(B>0&&B*B>9*L*T))continue;
      if(L){
        let d=Math.max(1,1+Math.ceil(J/L)), e=Math.max(0,d-L+1);
        let G=Math.min(...[a,b].map(c=>
          Math.max(0,Math.max(0,K-c+d-2)**2-f(c)**2)));
        if(Math.max(0,J)**2+L*e*G>L*T)continue;
      }
      if(L && L-1<K && Math.max(a,L)<2*K-2-(L-1))continue;
      keep.push([M,a,b]);
    }
  }
  let expected=s===90?[[88,47,41],[89,48,41],[90,45,45]]:[];
  if(JSON.stringify(keep)!==JSON.stringify(expected))throw [s,keep];
}

```

## Closing the three weight-90 rows

For (47,41,2), each outsider has at least 24 leaves whose opposite coefficient class has size at least 47. Only the 47-class can supply the opposite and therefore all leaves lie in the 41-class. Centers cannot share a leaf, so 48 are needed but only 41 exist.

For (48,41,1), the outsider has c=0 and has at least 25 leaves, all in the 41-class. Its neighbors have opposite-class counts at most 48; the exact-opposites degree bound in [Weil's proof](https://github.com/eliottcassidy2000/math/blob/1d6f979ac9b689f6246ea5e42f7d025a3c8550d8/research/weil-moore-odd-support-86-coefficient-pair-extrema.md) gives d≤48−25+2=25. Thus it has precisely 25 leaf neighbors. Its other 32 slots all consume excess (no singleton could cancel with the outsider), so each has exactly two receipts. Those receipts are the remaining 48 marks of one sign and 16 of the other. A cancelling triple must use two equal receipts, and all such pairs must have the same sign to cancel the same outsider value. Contradiction.

For (45,45,0), at each vertex there are at least 12−d(v) pure exterior slots seeing its own coefficient only. Each spends at least three excess. Thus 32≥E(v)+3(12−d(v)). Summing and using sum E=sum d(d−1) gives sum (d−2)²≤0. Equality forces degree two everywhere. All ten pure slots per vertex have exactly five inputs, forcing characteristic five. The 45 other exterior slots are singleton matches to opposite marks, exhausting every opposite receipt, so the inside edges stay within shores. This realizes the two cycle diagrams only as necessary conditions. It does not realize either one in a Moore graph.
