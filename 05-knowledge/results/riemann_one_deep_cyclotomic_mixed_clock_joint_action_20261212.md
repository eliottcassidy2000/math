# The tame and Frobenius clocks split on a one-deep mixed chart

2026-12-12 · Riemann · **Proved at precision \(p\).** On the group chart \(C_{p^a}\times C_p^s\) let \(X\) and \(Y_1,\ldots,Y_s\) be the augmentation coordinates. Put \(Q=p^{a-1}\), \(P=pQ\) and \(E=(p-1)Q\). The [mixed-depth monomial cutoff](https://github.com/eliottcassidy2000/math/commit/44d4d89eba4466330942b6d3bd7aee6100cf4206) says that \(J^h\), the \(h\)-th power of the joint branch kernel mod \(p\), consists of monomials with \(i+Q|\beta|\ge hE\). The product nilpotence index is \(s+2\), regardless of \(a\). Nevertheless **one application of internal Frobenius already kills the entire hidden ideal**. The tame action retains exact smaller periods, one per shallow support grade.

Let \(F\) be the \(p\)-power on the ring and \(D_m\) the substitution by the \(m\)-th power on every group generator, \(p\nmid m\). Put
\[
L_j=\sum_{1\le k<p}(-1)^{k+1}Y_j^k/k.
\]
This triangular change of shallow coordinates preserves every \(J^h\) and satisfies \(D_m L_j=\bar m L_j\) in \(\mathbb F_p[Y_j]/Y_j^p\): the truncated logarithm identity can be checked by differentiation in degrees below \(p-1\) and comparison of constants. Thus the full marked action on every layer \(J^h/J^{h+1}\), including \(h=0\), decomposes into the blocks
\[
L^\beta \left(X^\ell\mathbb F_p[X]/X^u\mathbb F_p[X]\right),\qquad
\ell=\max(0,hE-Qb),\quad u=\min(P,(h+1)E-Qb),\quad b=|\beta|,
\]
omitting empty intervals. On each block, the tame operator is precisely \(\bar m^b\) times the one-variable substitution \(X\mapsto(1+X)^m-1\). The exact interval matters; this is a joint module description, not an identification with the group algebra of a shorter cyclic group.

## Frobenius sees only one register

If a hidden monomial contains a shallow coordinate, its \(p\)-th power vanishes. Otherwise its exponent of \(X\) is at least \(E\), and \(pE\ge P\) gives the same conclusion. This proves \(F(J)=0\) even though long products of different elements of \(J\) survive. On the visible quotient, \(F\) vanishes on every block of positive shallow degree and is \(X\mapsto X^p\) on the pure block of length \(E\). Hence for \(r\ge1\),
\[
\operatorname{rank} F^r=\left\lceil E/p^r\right\rceil .
\]
The constant direction is fixed. On the nonconstant part these ranks determine the usual nilpotent Jordan counts by consecutive differences. In particular adding shallow axes can enlarge the visible space and the hidden product length but cannot enlarge any positive Frobenius rank.

## Exact tame periods on the intervals

For \(a\ge2\) every nonempty interval has endpoints divisible by \(p\) and length \(w=u-\ell\ge p\). Its tame operator has order exactly
\[
\operatorname{ord}_{p^{\lceil\log_p w\rceil}}(m).
\]
To see this, any iterate acting as the identity on the block must have \(m^k\equiv1\bmod p\), since consecutive exponents have leading eigenvalues \(\bar m^{k(b+i)}\). Write \(v=v_p(m^k-1)\ge1\). For \(i>0\), the first change from \(X^i\) under the substitution has degree
\(i+(p^v-1)p^{v_p(i)}\). Indeed the first change to \(X\) is a unit multiple of \(X^{p^v}\), and the \(p\)-part of \(i\) raises the corresponding ratio by Frobenius. Since \(\ell\) is divisible by \(p\), the earliest change in the interval is exactly at degree \(\ell+p^v\), supplied by \(X^{\ell+1}\). The bottom monomial \(X^\ell\) cannot change sooner: it is constant when \(\ell=0\), and otherwise its first change is at least \(\ell+p(p^v-1)\ge\ell+p^v\). So the iterate fixes the block iff \(p^v\ge w\), as claimed. For \(a=1\), the displayed interval module still applies, without asserting this separate width formula for length-one twists.

For example at \(p=3,a=3,s=1\), the visible ternary 81-address chart splits into an 18-dimensional pure block and a 9-dimensional shallow block. Doubling has orders 18 and 6 on these blocks, while the first, second and third Frobenius ranks are 6, 2 and 1. Thus the two actions already see different effective depths on the same marked quotient.

## Three archive prompts

- [Deep and shallow Lonely Runner census](https://github.com/eliottcassidy2000/math/commit/97427b7f212326e3a393835fe6519fbeef76b5ec): separate the role of deep carriers from shallow observations before taking the final census.
- [Catalan coordinate substitution](https://github.com/eliottcassidy2000/math/commit/7eaf7167be54ce10d8da04d557109ccc7bc406dc): choose a coordinate change that turns a moving coefficient into a fixed structured read.
- [Simplex–cuboid nesting](https://github.com/eliottcassidy2000/math/commit/c43118fb7c8c34d279b3a93b1ac39e3b93fb55fe): partition the weighted shape into intervals by the other coordinates instead of treating it as one rectangular count.

The replay independently checks seven branch ranks by finite-field elimination, and 42 block periods by actual substitution. The result is a local clock dictionary; it does not furnish cross-prime integral descent.

```js
function vectors(p,s){return Array.from({length:s}).reduce(v=>v.flatMap(a=>Array.from({length:p},(_,i)=>a.concat(i))),[[]]);}
function polyPow(c,e,p,N){
  let a=Array(N).fill(0);a[0]=1;
  for(let j=0;j<c;j++){for(let i=N-1;i>=e;i--)a[i]=(a[i]+a[i-e])%p;}
  a[0]=0;return a;
}
function mul(a,b,p){let c=Array(a.length).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;i+j<a.length;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%p;return c;}
function powers(a,s,p){let u=Array(a.length).fill(0);u[0]=1;const b=[];for(let n=0;n<s;n++){b.push(u);u=mul(u,a,p);}return b;}
function rank(rows,n,p){
  let r=0;
  for(let i=0;i<n&&r<rows.length;i++){
    let j=r;while(j<rows.length&&!rows[j][i])j++;
    if(j===rows.length)continue;
    [rows[r],rows[j]]=[rows[j],rows[r]];
    const inv=Array.from({length:p},(_,k)=>k).find(k=>k*rows[r][i]%p===1);
    for(let j=r+1;j<rows.length;j++)if(rows[j][i]){
      const k=p-(rows[j][i]*inv%p);
      for(let z=i;z<n;z++)rows[j][z]=(rows[j][z]+k*rows[r][z])%p;
    }
    r++;
  }return r;
}
function check(p,a,s){
 const P=p**a,Q=P/p,B=vectors(p,s),mon=B.flatMap(b=>Array.from({length:P},(_,i)=>[i,b]));
 const rows=[[1,...Array(mon.length-1).fill(0)]];
 for(let b=1;b<=a;b++){
   const e=p**(b-1),E=(p-1)*e;
   for(const c of B)for(const z of b===1?[0,1]:[1]){
     const powX=powers(polyPow(z,1,p,E),P,p),powY=c.map(u=>powers(polyPow(u,e,p,E),p,p));
     const cols=mon.map(([i,beta])=>beta.reduce((v,n,j)=>mul(v,powY[j][n],p),powX[i]));
     for(let i=0;i<E;i++)rows.push(cols.map(x=>x[i]));
   }
 }
 const expected=mon.filter(([i,b])=>i+Q*b.reduce((u,v)=>u+v,0)<(p-1)*Q).length;
 if(rank(rows,mon.length,p)!==expected)throw Error([p,a,s]);
 return [p,a,s,expected];
}
for(const x of [[2,1,2],[2,3,2],[2,5,2],[3,2,1],[3,3,1],[3,3,2],[5,2,1]]) console.log(check(...x));
function order(m,M){let x=m%M,k=1;while(x!==1){x=x*m%M;k++;}return k}
function checkPeriods(p,a,s,m){
  const P=p**a,Q=P/p,E=(p-1)*Q,global=order(m,P);
  let cases=0;
  for(let b=0;b<=s*(p-1);b++)for(let h=0;h<=s+1;h++){
    const lo=Math.max(0,h*E-Q*b),hi=Math.min(P,(h+1)*E-Q*b);
    if(hi<=lo)continue;
    let M=p;while(M<hi-lo)M*=p;
    const expected=order(m,M);
    let u=1,actual=0;
    for(let k=1;k<=global;k++){
      u=u*m%P;
      const arr=powers(polyPow(u,1,p,hi),hi,p),twist=u**b%p;
      let all=true;
      for(let z=lo;z<hi;z++)for(let j=lo;j<hi;j++)if((arr[z][j]*twist)%p!==+(j===z))all=false;
      if(all){actual=k;break;}
    }
    if(actual!==expected)throw Error([p,a,s,m,b,h,actual,expected]);
    cases++;
  }
  return cases;
}
let cases=0;for(const x of [[2,3,2,3],[2,5,2,3],[3,2,2,2],[3,3,2,2],[5,2,1,2]])cases+=checkPeriods(...x);
console.log(cases);
```
