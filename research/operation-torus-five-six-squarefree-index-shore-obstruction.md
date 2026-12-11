# Two extra rational reads can erase the split shore of the squarefree clock sieve

Start with rational \(2,5,10\) and the fixed \((2,2)\) torus phase \(\rho=((4+3i)/5)^2\) from the [four-index squarefree theorem](../05-knowledge/results/operation_torus_four_indices_fully_squarefree_erdos_20261211.md). The indices are taken in \(\mathbb F_p^\times\) for rational bases and in the full norm-one torus of order \(T=p-\epsilon,\ \epsilon=(-1\mid p)\), for \(\rho\). Ignore the finite set \(p\mid30\).

**Result.** Add \(20=2^2\cdot5\). The five whole indices are simultaneously squarefree with natural prime density **\(0.2828573783\ldots\)**. Add \(50=2\cdot5^2\) as well. The six whole indices are simultaneously squarefree with density **\(0.2218481178\ldots\)**, and **no split prime** passes. Neither claim requires first-power odd losses to be absent.

## Why the split contribution collapses at two

Squarefreeness of the torus index requires \((10\mid p)=-1\) by the inherited quadratic clock test, so precisely one of \(2,5\) is square. In the split carrier \(4\mid p-1\). If \(5\) is square and \(2\) is nonsquare, \(4=2^2\) is square but not fourth power. Hence one of \(5\) and \(20=4\cdot5\) must be a fourth power, so this entire branch fails the five-read test. In the other branch, \(20\) is nonsquare and adds no dyadic restriction; the remaining test is that \(2\) is square but not fourth power. These split conditions have mass \(1/16\): the three independent signs \((-1,2,5\mid p)=(+,+,-)\) have mass \(1/8\) and the conditional fourth-power test keeps half, by the [quartic kernel calculation](../05-knowledge/results/operation_torus_four_indices_fully_squarefree_erdos_20261211.md#2-independence-from-the-odd-radicals-after-fixing-the-base-class).

Adding \(50\) kills that remaining split branch: \(25=5^2\) is square but not fourth power there, so one of \(2,50\) is fourth power. On the nonsplit carrier \(v_2(p-1)=1\). All rational indices are already squarefree at 2, and the torus sign filter leaves mass \(1/4\), with no further dyadic cost from either new read.

## Odd local sectors and density

For odd \(\ell\) let \(q=\ell^2\), \(f=\varphi(q)\). Use the same valuation-rank-three Kummer kernel for \(2,5,\rho\) as in the four-read theorem. No independent radical is adjoined for the new products. In the rational triggered class \(p\equiv1\bmod q\), the coordinates \(U,V\) are uniform mod \(q\). The relevant zero forms are
\[
U,\quad V,\quad U+V,\quad 2U+V,\quad U+2V,
\]
with the last form omitted for five total reads. The first four kernels have pairwise intersection only at the origin: the pairwise determinants are units at every odd prime. For five rational forms, the only new nonunit determinant is \(3\), between the last two forms. Modulo 9 their two kernels intersect in three points, two extra beyond the common origin. Thus the rational pass probabilities are
\[
C_4(q)=1-\frac4q+\frac3{q^2},\qquad
C_5(q)=1-\frac5q+\frac{4+2\,\mathbf1_{\ell=3}}{q^2}.
\]
In particular, at the **first-power** test for \(\ell=3\) the first four slopes already exhaust every line of \(\mathbb F_3^2\). If \(p\equiv1\bmod3\), at least one of those four rational reads necessarily loses a factor of 3. That is different from the square-loss test just counted.

Define
\[
S_j(\ell)=1-\frac{1-C_j(q)(1-1/q)}{f},\qquad
N_j(\ell)=1-\frac{1-C_j(q)+1/q}{f}.
\]
The split triggers coincide and the nonsplit triggers are opposite; these are the same trigger averages as in the [original Kummer sieve](https://github.com/eliottcassidy2000/math/commit/482b8388c0c6c4c9703353ac97a93d9e336ec61b). There is one important exception to inserting the averaged split factor: on the remaining split five-read branch \((5\mid p)=-1\), so \(p\equiv1\bmod25\) cannot hold. **Omit the \(\ell=5\) split factor entirely.** At every other odd prime the odd cyclotomic coordinate is independent of the fixed signs, and the quartic condition is independent of the odd lifts after fixing the base Frobenius. On the nonsplit branch the combined sign \((10\mid p)=-1\) is independent of every odd base residue, as in the four-read proof.

Therefore the exact densities are
\[
\boxed{\delta_{\rm five}=\frac1{16}\prod_{\ell>2,\,\ell\ne5}S_4(\ell)+
 \frac14\prod_{\ell>2}N_4(\ell),\qquad
 \delta_{\rm six}=\frac14\prod_{\ell>2}N_5(\ell).}
\]
For every finite gate set the inherited Galois calculation applies with these new kernel events. To pass to the infinite product, an omitted square loss still requires \(p\equiv\pm1\bmod\ell^2\). Thus the [same square-loss tail bound](../05-knowledge/results/operation_torus_joint_odd_prime_power_defects_erdos_20261211.md) gives natural densities; no moving first-power bound is used. The displayed decimals come from products truncated at 50,000 with the numerical tails bounded by a constant times \(\sum_{\ell>50000}\ell^{-4}\).

## Three archive mechanisms

- The [binary three-chart collision floor](https://github.com/eliottcassidy2000/math/commit/5a2faac397c7891115cd589adfedb7bc48b3ad74) shows that individual observations can share a forced mixed constraint. Here the constraint is directly the rank-two rational kernel, not a binary Fourier model.
- The [Fano omission gap](https://github.com/eliottcassidy2000/math/commit/8825d187a73858cdd800e793ed9f6ff22f004fc5) suggests checking exact intersections before averaging. Here two lines have a three-point intersection modulo 9 despite having only the origin in common at other tested odd primes.
- The [Gaussian Fermat triangle](https://github.com/eliottcassidy2000/math/commit/e7f221710d5a2d33c093c5a84cc8f60b0f706a27) keeps a product’s two conjugate addresses separate. Here likewise the split/non-split carrier changes the trigger before any local probability is multiplied.

Replay audits 129,830 local ring pairs and all 5,130 good primes through 50,000; it is a check, not the density argument.

```js
(()=>{
 const assert=x=>{if(!x)throw Error('certificate failed');};
 const N=50000,A=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!A[p]){P.push(p);for(let j=p*p;j<=N;j+=p)A[j]=1;}
 const mod=(a,p)=>(a%p+p)%p,mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c,p)];
 const power=(x,n,p)=>{let y=[1,0];for(;n;n=Math.floor(n/2),x=mul(x,x,p))if(n%2)y=mul(y,x,p);return y;};
 const one=([a,b])=>a===1&&b===0,chk=(x,n,p)=>one(power([x,0],n,p));
 const B=[2,5,10,20,50],stats=[[0,0,0],[0,0,0]];let rings=0;
 for(const l of [3,5,7,11,13,17]){
   const q=l*l,C=[0,0];for(let u=0;u<q;u++)for(let v=0;v<q;v++){
     if(u&&v&&(u+v)%q&&(2*u+v)%q){C[0]++;if((u+2*v)%q)C[1]++;}
     rings++;
   }
   assert(C[0]===q*q-4*q+3&&C[1]===q*q-5*q+4+2*(l===3));
 }
 for(const p of P)if(p>5){
   const e=p%4===1?1:-1,R=p-1,T=p-e,I=power([25,0],p-2,p)[0],rho=[7*I%p,24*I%p];
   const base=!chk(10,R/2,p),twoSquare=chk(2,R/2,p),dyad=[false,false];
   for(let j=0;j<2;j++){
     const good=!one(power(rho,T/4,p))&&(R%4!==0||B.slice(0,4+j).every(x=>!chk(x,R/4,p)));
     assert(good===(base&&(e<0||(j===0&&twoSquare&&!chk(2,R/4,p)))));
     dyad[j]=good;
   }
   const k=e>0?0:1;stats[k][0]++;
   if(!dyad[0]&&!dyad[1])continue;
   let fail=0;
   for(const l of P)if(l>2){
     const q=l*l;if(q>Math.max(R,T))break;
     if(T%q===0&&one(power(rho,T/q,p))){fail=3;break;}
     if(R%q===0){
       if(B.slice(0,4).some(x=>chk(x,R/q,p))){fail=3;break;}
       if(chk(50,R/q,p))fail|=2;
     }
   }
   if(dyad[0]&&!(fail&1))stats[k][1]++;
   if(dyad[1]&&!(fail&2))stats[k][2]++;
 }
 let s5=1,n5=1,n6=1;
 for(const l of P)if(l>2){
   const q=l*l,F=q-q/l,c5=1-4/q+3/(q*q),c6=1-5/q+(4+2*(l===3))/(q*q);
   if(l!==5)s5*=1-(1-c5*(1-1/q))/F;
   n5*=1-(1-c5+1/q)/F;n6*=1-(1-c6+1/q)/F;
 }
 return {stats,rings,five:s5/16+n5/4,six:n6/4};
})()
```
