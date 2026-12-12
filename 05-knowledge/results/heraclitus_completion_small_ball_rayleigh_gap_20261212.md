# Distinct macro-template comparisons strictly lower the box Dirichlet benchmark

[Cauchy's sharp small-ball formula](https://github.com/eliottcassidy2000/math/commit/6ec32a7b71cb5044f11c2e112400454e95c3d3b1) gives \(2\exp(-\lambda_1/R^2)\) for the repeated-bit Gaussian completion limit. Here is an explicit upper bound on its otherwise implicit Dirichlet exponent for full-rank templates. It uses the common covariance in the actual comparison cube, not independent copies of scalar Gaussian bounds.

Let \(S\) be the signed cyclic shift on \(k\) coordinates, \(C\) the signed circulant of a \(k\)-bit template, \(D=(S-I)C\), and \(Q=DD^{\mathsf T}/k\). Assume \(C\) is nonsingular, for example whenever \(k\) is a power of two (the polynomial \(x^k+1\) is irreducible, and the sign polynomial has smaller degree). Put \(v=\#\) sign changes in one twisted window. All \(Q_{ii}=4v/k\). Let \(q=\max_{i\ne j}|Q_{ij}|\), taken to be zero at \(k=1\). If \(v=1\) then \(Q=(4/k)I\) and \(\lambda_1=\pi^2/2\). If \(v>1\), then \(q\ge4/k\) and
\[
 \lambda_1\le \frac{\pi^2v}{2}
  -\frac{\sqrt{\delta^2+4(16q/9)^2}-\delta}{2},
 \qquad \delta=\frac{3\pi^2v}{k}.
\]
In particular the independent-coordinate box benchmark \(\pi^2 v/2\) is never attained for \(v>1\), even though the diagonal diffusivities agree with that benchmark. For \((+,-,+,+)\) the bound uses \(v=3\) and \(q=2\).

**No hidden diagonal case.** Each row of \(D\) has \(v\) entries equal to \(\pm2\) and the rest zero. If \(v=1\), \(D/2\) is a signed permutation matrix and the formula follows by separation of variables. If \(Q\) were diagonal for \(v>1\), then \(DD^{\mathsf T}=4vI\). Since \(S^k=-I\), the inverse of \(S-I\) is \(-\tfrac12\sum_{\ell=0}^{k-1}S^\ell\) and each of its rows has squared norm \(k/4\). It would follow that the diagonal entries of \(CC^{\mathsf T}\) equal \(vk\), whereas the sign entries give exactly \(k\). Thus some off-diagonal entry of \(DD^{\mathsf T}\) is a nonzero multiple of four.

**Two explicit trial modes.** On the unit cube use \(F=\prod_\ell\cos(\pi x_\ell/2)\), of norm one, and a second norm-one function \(G\) that replaces the two factors at an off-diagonal maximizing pair \(i,j\) by \(\sin(\pi x_i)\), \(\sin(\pi x_j)\). They are orthogonal. Their diagonal energies under the form \(\frac12\int\nabla g^{\mathsf T} Q\nabla g\) are respectively \(\pi^2 v/2\) and \(\pi^2v/2+\delta\), since derivative cross terms vanish by parity and the two separated frequencies are doubled. The mixed energy is \(-16Q_{ij}/9\): each of the two cross terms uses \(\int_{-1}^1\cos(\pi x/2)(\sin(\pi x))'\,dx=4/3\) and its negative after integration by parts. The smaller eigenvalue of this compressed \(2\)-by-\(2\) energy gives the inequality. It is a certified bound, not a numerical eigenvalue fit, and makes no statement about the relative cube in singular models.

The literal signed shifts below check the diagonal rigidity and the quantized off-diagonal term across all 8,190 short templates.

```js
function test(){
let checked=0,ex;
for(let k=1;k<=12;k++)for(let w=0;w<2**k;w++){
 const f=i=>((w>>(i%(2*k)%k)&1)?1:-1)*(Math.floor((i+2*k)%(2*k)/k)?-1:1);
 const D=Array.from({length:k},(_,i)=>f(i+1)-f(i));
 let v=D.filter(Boolean).length,q=0;
 for(let r=1;r<k;r++){let n=0;for(let i=0;i<k;i++)n+=D[i]*(f(i+r+1)-f(i+r));q=Math.max(q,Math.abs(n));}
 if((q===0)!==(v===1)||q%4)throw Error([k,w,v,q]);
 if(k===4&&w===2)ex={k,v,qOverK:q/k};
 checked++;
}
return {checked,ex};
}
console.log(test())
```
