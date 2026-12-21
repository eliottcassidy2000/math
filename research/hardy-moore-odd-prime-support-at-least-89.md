# Odd Moore support at least 89 outside characteristics two and three

Conditional on the degree-57 Moore graph, a nonzero vector in ker(A+8I) over a field of characteristic other than 2 and 3 has at least 89 nonzero coordinates. At 89, the tests below leave only a largest opposite-coefficient class of size 88 and shore sizes (44,44) or (45,43), with a single outsider. None is asserted realizable.

Use [Fermat's 85-site proof](https://github.com/eliottcassidy2000/math/blob/7981b20be5f20fb0e31b14e13886576f296d23e7/research/fermat-moore-odd-eigenleg-support-at-least-85.md) and its notation: support size s, largest exact opposite-coefficient class size M=a+b (a≥b), L=s−M outsiders, excess h=s−58, support degree d(v), and D=s(s−114)+2ab+2⌊L²/4⌋ as the upper bound for Σ(d−1)². Write K=115−s. Retain its double-charge test. Use three additional charges:

1. **Pure slots.** At a vertex of the largest class with c opposite-coefficient marks, at least 57−d(v)−c−L exterior slots see only its own coefficient. Distinct slots have disjoint receipts. A nonzero pure sum needs at least five marks (and cannot vanish at all in characteristic zero), so each such slot consumes at least three excess receipts. If H(v)=Σ over its support neighbors of d(w)−1, then h≥H(v)+3(57−d(v)−c−L). Thus the prior lower bound for (d−1)² improves to f(c)² with
        f(c)=max(0,85−c−floor((s+L)/2),ceil((229−s)/3)−c−L−1).
   Sum the pure-slot inequality over the largest class, let t(v) be degree inside the class and E its cut to outsiders. Inside-neighbor charges are at least Σ t(v)(t(v)−1). Since t²−4t≥−4, it follows that (225−s−3L)M−6ab≤3E.

2. **Outsider budget.** Each outsider obeys d(v)−1≥K−1−n_(−x_v) by the original singleton test. Summing gives Σ_out(d−1)≥J=L(114−s)−2⌊L²/4⌋; when J>0 these sites use at least J²/L variance. Therefore an outsider has degree at least d*=max(1,1+ceil(J/L)) (all support vertices have a support neighbor because 8 is nonzero). This is the only use of this ceiling.

3. **Rebound.** The high-degree outsider has at least e=max(0,d*−L+1) neighbors in the largest class. For each such neighbor with c opposite marks, its inside-slot charge includes at least d*−1. The singleton bound says d(v)−1≥K−c+d*−2, in addition to f(c). Pay at least e times the smaller of the two nonnegative increments in squared slack from c=a,b. This is disjoint from the outsider's own variance charge.

Here is the integer replay. The cut bound E≤L+sqrt(LT) from Fermat, with T=D−af(b)²−bf(a)², is retained unchanged. The finite test excludes parameter pairs, not concrete graphs.

```js
for(let s=76;s<=89;s++){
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
      keep.push([M,a,b]);
    }
  }
  let expected=s===89?[[88,44,44],[88,45,43]]:[];
  if(JSON.stringify(keep)!==JSON.stringify(expected))throw [s,keep];
}
```

A sign-only atlas misses the exact opposite pairs; a total variance atlas misses the rebate forced at their neighbors. Characteristic three does not pass the pure-slot test, so its 76-site analysis remains separate.
