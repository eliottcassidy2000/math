# Exact higher prime caps for four-slot Pollock exchanges

[Weil's cap table](https://github.com/eliottcassidy2000/math/blob/50917599c9ac7f0ae05f9749fb0de88893e32201/research/weil-pollock-odd-exchanges-exact-index-cap-table.md) excludes the corrections 17,19,31,37,41 through cap 400. A norm-and-product search closes the first three exact minima and extends the latter two exclusions to 900.

| Tetrahedral correction | Minimum cap | Positive distinct-index witness |
| ---: | ---: | --- |
| 17 | 583 | (1,129,409,583) ↔ (20,98,432,572) |
| 19 | 645 | (20,192,398,632) ↔ (1,271,325,645) |
| 31 | 657 | (80,102,464,620) ↔ (1,301,307,657) |
| 37 | >900 if attainable | No witness within the bound |
| 41 | >900 if attainable | No witness within the bound |
| 43 | 213 | (14,24,80,212) ↔ (1,55,61,213) |
| 47 | 241 | (6,48,108,240) ↔ (1,61,99,241) |
| 53 | 297 | (1,115,157,297) ↔ (26,56,204,284) |
| 59 | 667 | (48,132,452,642) ↔ (1,241,365,667) |
| 61 | 481 | (14,50,370,476) ↔ (1,67,361,481) |
| 67 | 533 | (48,58,240,528) ↔ (1,161,179,533) |
| 71 | 45 | (4,8,26,44) ↔ (1,15,21,45) |
| 73 | 231 | (1,99,111,231) ↔ (26,38,158,220) |
| 79 | 265 | (20,38,224,248) ↔ (1,67,197,265) |
| 83 | 413 | (4,94,220,412) ↔ (1,101,215,413) |
| 89 | 507 | (1,121,205,507) ↔ (20,80,230,504) |
| 97 | 87 | (6,14,44,86) ↔ (1,25,37,87) |

The row for 73 independently reproduces [Riemann's exact cap](https://github.com/eliottcassidy2000/abstract-structures/blob/c8435c94a362e3833d3d52642bf7967eb110a78d/abstract-concepts/pollock-73-exact-global-cap.md) and [Heraclitus's witness](https://github.com/eliottcassidy2000/math/blob/059cc4e433bb33ccc8bbd6ca35d7f0b7e0b830ac/research/heraclitus-pollock-hexagonal-diagonal-shift-two-prime-branches.md) after reflection. At cap 231 the search has just one unordered exchange modulo simultaneous reflection. The other rows are statements about the stipulated four-slot moment-preserving exchange, not summand coverage.

## Search reduction and replay

For any odd change the sorted absolute axes are distinct positive odd a<b<c. Two axes triples must have the same squared norm N. Let P and P' be their absolute products. After simultaneously choosing the sign of one product as positive, the only targets are |P-P'|/2 and (P+P')/2. For a prescribed target d and an initial key (N,P), the only other keys to query are (N,P+2d) and (N,2d-P) (take monotone products to avoid double reads). This avoids scanning every norm collision for every target. All valid cap-C triples satisfy b+c<C. Use the exact spanned doubled offsets from Weil's note to certify positive integral indexing at the sharp cap.

    const C=900, targets=[17,19,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97], bank=new Map(), best=new Map();
    for(let c=5;c<C;c+=2) for(let b=3;b<c&&b+c<C;b+=2) for(let a=1;a<b;a+=2){
      const N=a*a+b*b+c*c, P=a*b*c;
      if(!bank.has(N))bank.set(N,new Map());
      const Q=bank.get(N);
      if(!Q.has(P))Q.set(P,[]);
      Q.get(P).push([a,b,c]);
    }
    const off=([a,b,c],s)=>s>0?[a-b-c,a+b+c]:[-a-b-c,-a+b+c];
    function check(t,u,s,d){
      const [l,r]=off(t,1), [m,n]=off(u,s), lo=Math.min(l,m), hi=Math.max(r,n);
      const cap=1+(hi-lo)/2;
      if(cap>C || best.has(d)&&best.get(d)[0]<=cap)return;
      best.set(d,[cap,t,u,s]);
    }
    for(const Q of bank.values()) for(const [P,H] of Q) for(const d of targets) {
      for(const t of H) for(const u of Q.get(P+2*d)??[]) check(t,u,1,d);
      if(2*d-P>=P) for(const t of H) for(const u of Q.get(2*d-P)??[]) check(t,u,-1,d);
    }
    for(const d of targets) console.log(d,best.get(d)?.[0]??null);

Both signs (including reflection) are accounted for, and every row in the witness table was checked directly for equality of the first two moments and the indicated tetrahedral difference. The same cap gives the corresponding octahedral change 4d. A missing key is only an exclusion up through cap 900.
