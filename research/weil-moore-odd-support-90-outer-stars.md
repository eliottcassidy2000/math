# Weight 89 is impossible; weight 90 zero-sum eigenlegs have two equal shores

Assume a degree-57 Moore graph exists. In prime characteristic \(p\ge5\), a nonzero vector with zero neighbor sum at each vertex outside its support has support at least 90. For an actual \(+7\) or \(-8\) eigenvector of weight 90, at \(p\ge7\) the coefficients must be \(a,-a\) on two equally large shores of 45 each. The same is true at \(p=5\) if the vector is zero-sum. No witness is claimed.

Combine [Hardy's 89-site replay](https://github.com/eliottcassidy2000/math/blob/4923b8a427af62f4755341dc9124ff2d431181d1/research/hardy-moore-odd-prime-support-at-least-89.md) with the [exact opposite-partner inequality](https://github.com/eliottcassidy2000/math/blob/1d6f979ac9b689f6246ea5e42f7d025a3c8550d8/research/weil-moore-odd-support-86-coefficient-pair-extrema.md). Write \(K=115-s\), \(c(v)=|\{w:x_w=-x_v\}|\), \(M_1\) for the largest single coefficient class, and \(E(v)=\sum_{w\sim v,\ w\in S}(d(w)-1)\). The inequality is
\[
 c(v)<K\ \Longrightarrow\ 
 d(v)\le M_1-K+2,\quad c(v)\ge 2K-M_1-2.
\]
Also \(c(v)\ge K-d(v)+E(v)\). If there are \(L>0\) outsiders to a largest opposite pair with shores \(a_0\ge b_0\), then some outsider has \(c(v)\le\lfloor L/2\rfloor\) and \(M_1\le\max(a_0,L)\). When \(\lfloor L/2\rfloor<K\), any viable tuple therefore has \(\max(a_0,L)+\lfloor L/2\rfloor\ge2K-2\). In the replay below the pre-existing bound \(M\ge2(114-s)\) makes that floor \(<K\) throughout \(76\le s\le90\). This cuts both weight-89 profiles and leaves three at 90. The outsider degree lower bound in the replay is available from the exterior equation alone in this range: for L>0 the mean (J/L) is at least (114-s-L/2ge3), so the maximum with 1 in the degree formula is redundant.

## Eigenvector and zero-sum filters at weight 90

Here \(K=25\), \(h=32\), and the three profiles are (47,41;2 outsiders), (48,41;1), (45,45;0).

* **One outsider.** Its \(c(v)=0\), and \(M_1=48\). Hence \(d(v)=25\), \(E(v)=0\), and no exterior slot is a single. The 32 exterior slots each use exactly two receipts, because the interiors cost zero excess and the total excess is 32. All other coefficients are \(\pm a\), so the outsider coefficient must be \(\pm2a\). Its 25 support neighbors are degree-one leaves. In an eigenvector with eigenvalue \(\lambda\in\{7,-8\}\), the leaf equations force \(\lambda\ne0\) and every leaf has the same coefficient, with outsider coefficient equal to \(\lambda\) times that leaf value. The center then forces \(\lambda^2=25\) in the field. This is incompatible with \(\lambda=\pm2\) in every characteristic \(p\ge5\), since \(25-4=21\) would require \(p=7\) and neither \(7\) nor \(-8\) is \(\pm2\) mod 7.
* **Two outsiders.** \(M_1=47\), so each must have \(c(v)=1\). They are opposite. Each has \(d(v)=24\), \(E(v)=0\), and exactly one exterior single, which receives the other outsider. Thus they are nonadjacent. The 32 other exterior slots each use exactly two receipts, since they exhaust the excess. Every support neighbor is a degree-one main-shore leaf. At either center the eigenvector equations therefore force \(\lambda^2=24\) in the field; for \(7\) or \(-8\) the only prime \(\ge5\) that can satisfy this is 5. In a zero-sum vector the two outsiders cancel while the main shores sum to \(6a\ne0\) in every allowed characteristic, so this case is impossible on the zero-sum lattice.
* **No outsiders.** The remaining profile is the claimed equally sized signed pair.

The first weight-90 obstruction uses only exterior sums; the additional leaf equations and zero-sum test are needed for the stronger classification. This does not address ternary lifts or the existence of Moore-57.


At weight 90 there is a further characteristic cutoff. In the balanced case, the no-triple count gives \(d_0(v)\ge -4+E(v)/2\). If every support degree were at least five, then \(E(v)\ge4d(v)\) and \(d(v)\ge d_0(v)\ge2d(v)-4\), impossible. At a vertex of degree at most four, the signed difference \(d_0(v)-(d(v)-d_0(v))\) must represent the eigenvalue modulo \(p\). Neither eigenvalue has a representative in \([-4,4]\) for any prime \(p\ge13\). For \(p=11\) and the \(+7\) leg, the only such representative is \(-4\). Every degree is then at least four, and at a degree-four vertex \(d_0=0\); but \(E(v)\ge12\) gives \(d_0\ge2\). Thus weight 90 is also impossible on the \(+7\) leg at \(p=11\).

## Exact tuple replay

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
      if(L && Math.max(a,L)+Math.floor(L/2)<2*K-2)continue;
      keep.push([M,a,b]);
    }
  }
 const want=s===90?[[88,47,41],[89,48,41],[90,45,45]]:[];
  if(JSON.stringify(keep)!==JSON.stringify(want))throw [s,keep];
}
```
