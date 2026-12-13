# Erdős–Straus: antipodal walk on both sides of one port

[Primitive lattice-port geometry and reciprocity](erdos_straus_primitive_port_geometry_20261213.md) gives both forms, and [Elsholtz and Tao](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/counting-the-number-of-solutions-to-the-erdosstraus-equation-on-unit-fractions/A1AB4837F744ED30E0F1243E65C2B646) give the classical type distinction. Here we change which coordinate is fixed. Fix a prime p≡1 mod4 and an odd port w≡3 mod4. The two integers whose divisors may be assigned to the primitive legs are

    M_I = (pw+1)/4,         M_II = (p+w)/4.

Type II need only be tested when 3w≤p+4: w≤u+v≤uv+1≤M_II+1. In range M_II<p, and M_I is always coprime to p. Both M are coprime to w.

On the multiplicative group G=(Z/wZ)^*, start at 1; prime ℓ with exact exponent e in M is a move of signed size −e,...,+e in units of ℓ. Each signed choice j sends ℓ^j to v when positive, ℓ^(−j) to u when negative, and all unused powers to t. Because u,v must be coprime, every ordered factor assignment M=tuv has exactly one such word. A word lands at −1 if and only if w divides u+v. Set h=(u+v)/w to output the denominators as in the primitive port table. Thus the exact count of ordered witnesses in each row, with port fixed, is the coefficient of [−1] in the group-algebra product of the finite signed-step sums. This is a transfer on at most φ(w) states; marking a predecessor recovers an actual witness.

## What the two charts share

The bridge M_I−w M_II=(1−w²)/4 precisely controls shared odd prime labels. An odd prime dividing either chart divides both if and only if it divides w²−1. The factors outside this seam cannot be shared. In particular at w=3, the odd prime supports are disjoint, and each row works exactly when its integer contains a prime 2 mod 3. This gives a two-row test, with the same graph but necessarily different prime labels outside the seam. It is not a claim of probabilistic independence.

For p≤2000 and p≡1 mod4, at port 3 there are 95 primes with both witnesses, 33 with Type II only, 13 with Type I only and 6 with neither. The first one-sided examples are 17 (II only) and 73 (I only); e.g. 73 has the Type I witness (22,110,4015) at w=3. Each of the 6 dual failures is repaired at w=7: 241 → (62, 2169, 134478); 409 → (104, 6544, 85072); 769 → (194, 21532, 2088604); 1249 → (314, 56205, 17648370); 1321 → (332, 63408, 5262864); 1489 → (374, 81895, 2784430). The first dual failure of both ports 3 and 7 is 2521, and 11 fails as well, but port 15 succeeds. This is a finite classification in the displayed range, not a universal bound on w.

## Replay

The following uses Number only in a checked small range, and exhausts 4380 rows by comparing the Cayley transfer against literal divisor assignments. It also checks the cross-multiplied Egyptian-fraction identity for every hit. Replace the final text() by console.log() in Node.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const factor=x=>{const a=[];for(let d=2;d*d<=x;d++)if(x%d===0){let e=0;while(x%d===0)x/=d,e++;a.push([d,e]);}if(x>1)a.push([x,1]);return a};
const count=(M,w)=>{
  let f=new Map([[1%w,1]]);
  for(const [p,e] of factor(M)) {
    let g=new Map;let pow=1;
    let inv=1;while((inv*p)%w!==1%w)inv++;
    for(let j=0;j<e;j++)pow=pow*inv%w;
    for(let j=-e;j<=e;j++,pow=pow*p%w)
      for(const [x,n] of f) {let k=x*pow%w;g.set(k,(g.get(k)??0)+n);}
    f=g;
  }
  return f.get((w-1)%w)??0;
};
let pass=0, trials=0,sample=[null,null],last=[0,0],hist={};
for(let p=5;p<=2000;p+=4)if(factor(p).length===1&&factor(p)[0][1]===1){
  for(let w=3;w<=Math.min(63,(p+4)/3);w+=4){
    const row=[];
    for(let kind=0;kind<2;kind++){
      const M=kind===0?(p+w)/4:(p*w+1)/4;
      let ctr=0;
      for(let u=1;u<=M;u++)if(M%u===0)for(let v=1;v<=M/u;v++)if(M%(u*v)===0&&gcd(u,v)===1&&(u+v)%w===0){
        const t=M/(u*v),h=(u+v)/w;
        const a=kind===0?[M,p*t*h*u,p*t*h*v]:[t*h*u,t*h*v,p*M];
        if(4*a[0]*a[1]*a[2]!==p*(a[0]*a[1]+a[1]*a[2]+a[2]*a[0]))throw 'conversion';
        ctr++;
      }
      if(count(M,w)!==ctr)throw [p,w,kind,M,count(M,w),ctr];
      row.push(ctr);
      pass+=!!ctr;trials++;
    }
    if(w===3){hist[row.map(x=>+!!x).join('')]=(hist[row.map(x=>+!!x).join('')]??0)+1;if(row[0]&&!row[1]&&!sample[0])sample[0]=p;if(row[1]&&!row[0]&&!sample[1])sample[1]=p;}
  }
}
text({trials,pass,sample,hist});
```
First twelve misses of both 3 and 7, followed by their first successful port: [[2521,15],[3049,11],[4729,11],[5209,11],[8761,11],[12289,11],[14401,11],[15289,11],[16921,15],[20521,11],[21169,31],[21529,11]].
