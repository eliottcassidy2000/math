# A linear pole bound for high-precision periodic-wire counts

The [periodic-wire coefficient decoder](https://github.com/eliottcassidy2000/math/blob/b348d532fbe5cb1be6ff983ed76e51d67e2623e7/research/erdos600_periodic_exact_slice_count_cartier_prime_powers_20261214.md) keeps the exact balance and score as coefficient indices but uses a working denominator Q^(p^(a−1)) modulo p^a. A precision-graded decoder keeps denominator powers **at most a**. For fixed variable count this gives running time polynomial jointly in the target bit lengths, the requested precision a, and the numerical prime and polynomial degrees. For periodic wires with bounded full charges and a fixed number of phases, this is polynomial even when precision varies. It is a modular count at an exact score, not an exact full-integer count.

The method uses the [Cartier coefficient read](https://numdam.org/item/JTNB_2015__27_1_245_0/) and a rational-function version of the compact p/Q viewpoint in [Rowland–Yassawi's later work](https://arxiv.org/abs/2408.00750). The contribution here is the explicit guarded update and degree ledger for a rational transfer denominator with any fixed number of marks; no novelty claim is made for p/Q numeration.

## Spend a digit of precision only when raising the pole

Let Q(0)=1 and R=(Q(x)^p−Q(x^p))/p, an integer polynomial. For a vector of digits d let C_d be Cartier section: retain monomials with exponents congruent to d and divide their offset exponents by p. Keep a state of the form
$$
F_{\rm cur}=\sum_{v=0}^{a-1}p^v\,P_v(x)/Q(x)^{v+1}.
$$
Start with P₀=P and all other P_v=0. For one layer v put m=v+1, n=ceil(m/p), and multiply its numerator by Q^(pn−m). Expand the new denominator using Q(x)^p=Q(x^p)+pR. After discarding terms j≥a−v, the term going from layer v to layer v+j has numerator contribution
$$
 (-1)^j\binom{n+j-1}{j}\,
 Q(x)^{m-n}\,
 C_d\left(P_v(x)Q(x)^{pn-m}R(x)^j\right).
$$
Indeed the expansion denominator before section is Q(x^p)^(n+j); after section it is Q(x)^(n+j). Multiplication by Q^(m−n) upgrades it to Q^(m+j), exactly the normalization required at layer v+j. The prefix factor p^(v+j) carries the j paid precision digits. Layers can be accumulated modulo p^(a−v), and all output coefficients of that layer can be reduced immediately. After reading the least significant digits of all exact requested indices, the answer is Σ_v p^v P_v(0), because Q(0)=1.

## Bounded box and cost

Write D_i=deg_i(Q) and c_i=max(0,deg_i(P)−D_i). Inductively deg_i P_v≤(v+1)D_i+c_i. The polynomial inside the section has degree at most p(n+j)D_i+c_i, since deg_i R≤pD_i. The section divides by p, and the normalization adds (m−n)D_i, giving (v+j+1)D_i+c_i. Thus every live numerator lies in the box ∏_i[0,a D_i+c_i]; temporary multiplication uses at most p times those bounds. There are a layers and at most a(a+1)/2 layer updates per digit. Ordinary dense polynomial arithmetic is already polynomial in the stated quantities when the variable count is fixed, with arithmetic on O(a log p) coefficient bits. In particular at dyadic precision a=40 the maximal pole is 40, not 2^39. The argument works for every rational coefficient query with Q(0)=1, whether or not it comes from a wire.

## Why the exact index survives

The only terms discarded have coefficient divisible by p^a **as power series**, since the denominators have unit constant coefficient. The score index is never reduced modulo p^a; it is read digit by digit together with balance and length. This is analogous to the [prime-power repeated forest cut](https://github.com/eliottcassidy2000/math/blob/5543c9b6dd87771d473f8cecd279bcdb617eae20/research/erdos600_repeated_forest_prime_power_score_counts_20261214.md) in that insufficient-precision terms can be discarded, but here the residual order controls pole growth instead of orbit period. Zero residue still cannot certify that no exact-score move exists.

The following independent replay compares 1,428 periodic-wire coefficients with literal enumeration. At index 10^50+7 it also checks a geometric coefficient mod 2^40 (residue 2187) and a bivariate binomial coefficient mod 2^12 (residue 2339) against independent direct formulas.

```javascript
function reader(P,Q,p,A){
 const z=P[0].length-1,K=x=>x.join(","),unit=K(Array(z).fill(0));
 const bp=BigInt(p),M=bp**BigInt(A), M1=M*bp;
 const lift=L=>new Map(L.map(t=>[K(t.slice(0,z)),BigInt(t[z])]));
 P=lift(P);Q=lift(Q);
 const vec=x=>x.split(",").map(Number);
 function add(T,k,c,m=M){let x=((T.get(k)||0n)+c)%m;if(x)T.set(k,x);else T.delete(k);}
 function mul(P,Q,m=M){
  let T=new Map();
  for(const [a,c] of P)for(const [b,e] of Q){
   const u=vec(a),v=vec(b);add(T,K(u.map((x,i)=>x+v[i])),c*e,m);
  }
  return T;
 }
 const U=new Map([[unit,1n]]);
 const power=[U];for(let i=1;i<=A+p;i++)power.push(mul(power[i-1],Q,M1));
 const S=new Map(power[p]);
 for(const [x,c] of Q)add(S,K(vec(x).map(t=>t*p)),-c,M1);
 for(const [x,c] of S){if(c%bp)throw Error("Frobenius residual");S.set(x,c/bp);}
 const rp=[U],mp=[M];for(let i=1;i<A;i++){rp.push(mul(rp[i-1],S));mp.push(mp[i-1]/bp);}
 return function read(T){
  let v=[P];T=T.map(BigInt);
  while(T.some(Boolean)){
   const ds=T.map(x=>Number(x%bp));T=T.map(x=>x/bp);
   let w=Array.from({length:A},()=>new Map());
   for(let h=0;h<v.length;h++)if(v[h].size){
    const m=h+1,n=Math.ceil(m/p);let c=1n;
    for(let j=0;h+j<A;j++){
     const prec=mp[h+j],Z=new Map(),C=mul(mul(v[h],power[p*n-m],prec),rp[j],prec);
     for(const [k,a] of C){
      const e=vec(k);
      if(e.every((x,i)=>x%p===ds[i]))add(Z,K(e.map((x,i)=>(x-ds[i])/p)),c*a,prec);
     }
     for(const [k,a] of mul(Z,power[m-n],prec))add(w[h+j],k,a,prec);
     c=-c*BigInt(n+j)/BigInt(j+1);
    }
   }
   v=w;
  }
  return (v.reduce((s,P,h)=>s+(P.get(unit)||0n)*bp**BigInt(h),0n)%M+M)%M;
 };
}
function check(){
 const Q=[[0,0,0,1],[1,0,0,-1],[1,1,1,-1],[2,1,1,1],[2,1,0,-1]],P=[[0,0,0,1],[1,1,0,1],[1,1,1,-1]];
 let checked=0;
 for(const [p,a] of [[2,1],[2,2],[2,3],[2,5],[3,1],[3,2],[5,2]]){
  const read=reader(P,Q,p,a),m=BigInt(p)**BigInt(a);
  for(let n=0;n<=7;n++){
   const tab=Array.from({length:n+1},()=>Array(n+1).fill(0n));
   for(let mask=0;mask<2**n;mask++){
    let k=0,s=0,prev=0;
    for(let i=0;i<n;i++){const b=mask>>i&1;k+=b;s+=prev*b;prev=b;}
    tab[k][s]++;
   }
   for(let k=0;k<=n;k++)for(let s=0;s<=n;s++){
    if(read([n,k,s])!==tab[k][s]%m)throw Error("wire");
    checked++;
   }
  }
 }
 const n=10n**50n+7n, m=2n**40n;let b=1n,a=3n;
 for(let j=n;j;j>>=1n){if(j&1n)b=b*a%m;a=a*a%m;}
 const u=reader([[0,1]],[[0,1],[1,-3]],2,40)([n]);
 if(u!==b)throw Error("geometric");
 const k=8n;let B=1n;
 for(let j=1n;j<=k;j++)B=B*(n+j)/j;
 const binom=reader([[0,0,1]],[[0,0,1],[1,0,-1],[0,1,-1]],2,12)([n,k]);
 if(binom!==B%4096n)throw Error("binomial");
 return {checked,geometric:String(u),binomial:String(binom)};
}
console.log(check());
```
