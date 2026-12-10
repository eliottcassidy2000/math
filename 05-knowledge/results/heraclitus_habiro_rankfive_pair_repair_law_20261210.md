# Exact rank-five finite-field law for the one-line Habiro certificate

[Fermat's local/global determinant factorization](https://github.com/eliottcassidy2000/math/commit/30d0d5f5569622117324c1c253d2276854533d62) gives an exact certificate probability at rank three. At rank five ($r=5,c=3$), the two determinants share data, so multiplying their marginal probabilities is not justified. The following counts their **joint** success in the independent-label model and reduces the global factor to three projective lines.

## The merged graph

Write $q=p$, $\theta=1-1/q$. For each of the three unmerged vertices $j=3,4,5$, its two edges to the merged vertex impose $u_j(z_j)=v_j(z_j)=0$ on $z_j\in k^3$. If some $u_j,v_j$ are dependent, the square merged matrix $G$ is singular. Otherwise each pair leaves a projective line $\ell_j$ of possibilities. Conditional on the six parallel-edge labels, the three remaining edges form a triangle with independent uniform labels.

* If the three lines are equal, the reduced triangle has rank at most two.
* If exactly two are equal, the edge between them must be nonzero (probability $\theta$). It then identifies those variables, and the other two edges form a uniform $2\times2$ matrix, independent of that edge. The probability is $\theta^2(1-q^{-2})$.
* If the lines are all distinct, the two entries on each edge are independent uniform scalars, even if the three lines lie in one plane. The determinant is the difference, up to sign, of two independent products of three uniform scalars. Each product vanishes with probability $1-\theta^3$ and is otherwise uniform nonzero. The probability of an invertible triangle is $2\theta^3-\theta^5$.

In particular the **marginal** probability of invertible $G$ is
\[
 [(1-q^{-3})(1-q^{-2})]^3
 \left[\frac{(L-1)(L-2)}{L^2}(2\theta^3-\theta^5)
 +\frac{3(L-1)}{L^2}\theta^2(1-q^{-2})\right],
 \qquad L=q^2+q+1.
\]

## Include the shared local determinant

Condition on $a=a_{12}\ne0$ and take $K=\ker a$. The ordinary part of the local test requires that the three flattened rows $(u_j|_K,v_j|_K)$ be independent in $k^4$; the last power row then succeeds independently with probability $\theta$. Count the three projected pairs as ordered $2\times2$ matrices.

* A rank-two projected pair has $q^2$ lifts, all independent as full labels, and their annihilators $\ell_j$ are the $q^2$ projective lines outside $K$, each occurring once.
* A rank-one projected pair has $q^2-q$ lifts with full independent labels, all giving its fixed kernel line in $K$: exactly $q$ lifts keep the two rows proportional.
* A zero pair gives no valid lift.

The code below loops over only the independent projection triples, fixing the first matrix by its rank-one/rank-two orbit under left and right $\mathrm{GL}_2$. It counts the lifts with all-distinct annihilator lines ($N_3$) and exactly two equal ($N_2$); the equal-three lifts contribute zero. The exact probability that **both** determinants pass is
\[
 (1-q^{-3})\theta\,q^{-18}
 \bigl[N_3(2\theta^3-\theta^5)+N_2\theta^2(1-q^{-2})\bigr].
\]
For example it is about $0.157103,0.450628,0.617079$ at $q=3,5,7$, respectively. The all-label-surjectivity condition needed to model a uniform Grassmannian target is automatic on success (already from $G$). To condition on it, divide by $\prod_{i=0}^2(1-q^{i-15})$, since there are 15 independent labels on the six-dimensional marked space. These are counts of full-rank **certificates**, not a claim to classify every successful repair on the degenerate locus.

There is also a useful deterministic description of the local exceptional axes. With the six labels fixed and $u_3,u_4,u_5$ independent, put $U=[u_3,u_4,u_5]$ and $V=[v_3,v_4,v_5]$ in $D^*$. For $a\ne0$, the three ordinary rows lose rank exactly when the line $ka$ is an eigenline of $VU^{-1}$. Indeed a combination of the flattened pairs vanishes modulo $ka$ exactly when both $Ux$ and $Vx$ lie on that line, and $Ux\ne0$ for $x\ne0$. This locates the bad choices of $a_{12}$ before any power-label sampling.

```javascript
function count(p) {
  // v=(u'_1,u'_2,v'_1,v'_2); rank-1 mark is its kernel line in k^2.
  const mod=x=>(x%p+p)%p;
  const inv=Array(p).fill(0);
  for(let a=1;a<p;a++)for(let b=1;b<p;b++)if(a*b%p===1)inv[a]=b;
  const V=[];
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)
    for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(a||b||c||d) {
      const rank=mod(a*d-b*c)?2:1;
      let mark=-1;
      if(rank===1){const [x,y]=(a||b)?[a,b]:[c,d];mark=x?mod(y*inv[x]):p;}
      V.push({x:[a,b,c,d],rank,mark});
    }
  const first=[V.find(o=>o.x.join()==="1,0,0,0"),V.find(o=>o.x.join()==="1,0,0,1")];
  const P=p*p,H=P-p;
  let distinct=0n,repeated=0n;
  for(const f of first) {
    const tally=new Map();
    function quotient(x) {
      const z=x.slice(1).map((v,i)=>mod(v-x[0]*f.x[i+1]));
      const t=z.findIndex(v=>v!==0);
      return t<0?null:z.map(v=>mod(v*inv[z[t]])).join();
    }
    const Q=V.map(o=>quotient(o.x));
    for(let j=0;j<V.length;j++)if(Q[j]!==null)
      for(let k=0;k<V.length;k++)if(Q[k]!==null&&Q[k]!==Q[j]){
        const rows=[f,V[j],V[k]];
        const marks=rows.filter(o=>o.rank===1).map(o=>o.mark);
        const s=new Set(marks).size;
        const key=(3-marks.length)+","+s;
        tally.set(key,(tally.get(key)??0)+1);
      }
    const copies=f.rank===1?(P-1)**2/(p-1):(P-1)*(P-p);
    for(const [key,n] of tally) {
      const [u,s]=key.split(",").map(Number);
      let A=0,B=0;
      if(u===3){A=P*(P-1)*(P-2);B=3*P*(P-1);}
      if(u===2){A=P*(P-1);B=P;}
      if(u===1){if(s===2)A=P;else B=P;}
      if(u===0){if(s===3)A=1;if(s===2)B=1;}
      distinct+=BigInt(n)*BigInt(copies)*BigInt(H)**BigInt(3-u)*BigInt(A);
      repeated+=BigInt(n)*BigInt(copies)*BigInt(H)**BigInt(3-u)*BigInt(B);
    }
  }
  const q=BigInt(p), s=q-1n;
  const num=(q**3n-1n)*s*(distinct*(2n*s**3n*q**3n-s**5n*q)
          +repeated*q*q*s*s*(q*q-1n));
  const den=q**28n;
  return {counts:[String(distinct),String(repeated)],num:String(num),den:String(den),prob:Number(num)/Number(den)};
}
for(const p of [3,5,7]) console.log(p,count(p));
```
