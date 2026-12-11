# Two bits diagnose the marked norm orbit; three are needed off mark

**PROVED for the binary pencil with base of norm F₄ and any relative degree r≥2.** Keep any subset of line profiles through [1]. For the marked unit coordinate e₀, membership in the localized integral lattice is equivalent to membership **modulo 4**. Modulo 2 is insufficient. For either unmarked unit coordinate e₁,e₂, membership modulo 8 is necessary and sufficient as a universal test: modulo 4 still gives one precise false-positive pattern for each (BE for e₁, CD for e₂, in the six-type notation below).

More generally the surviving quotient over Z₂ has **no finite factor larger than 2**, regardless of retained types. Thus for an arbitrary integer target already known to be in the rational span, modulation by 2 is sufficient. The two- and three-bit effects above detect lack of rational membership. This is a profile-lattice test, not deletion of directions of the original norm-class bank.

## 1. Exact six-type lattice

Use the [six integer profiles and their counts](https://github.com/eliottcassidy2000/math/commit/20aceff24298398ae3f96e2b18371aafd7ace3da):

    A=(3,0,0), B=(2,1,0), C=(2,0,1),
    D=(1,2,0), E=(1,0,2), F=(1,1,1).

Multiplicity does not change the lattice, so only 64 possible type subsets matter. The following table lists nonzero Smith entries over Z₂ (unit entries shown as 1); the number of zero entries up to three is the free rank.

| Nonzero Smith entries | Number of type subsets |
|---|---:|
| none | 1 |
| 1 | 6 |
| 1,1 | 15 |
| 1,2 | 3 |
| 1,1,1 | 29 |
| 1,1,2 | 9 |
| 1,2,2 | 1 |

The case with two factors of 2 is exactly ADE. To check the table, use the gcd of minors of orders 1,2,3 and keep the 2-parts of their successive ratios. The replay does this for every subset; it separately appends e_j and compares the resulting rational rank and saturation index. Equality of both exact signatures proves membership because the old row span is contained in the enlarged one. To test the modular variants, explicitly generate the additive spans over Z/2, Z/4 and Z/8. This gives all false positives:

| Target | Modulo 2 | Modulo 4 | Modulo 8 |
|---|---|---|---|
| e₀ | D, E, CD, BE, DE, DF, EF, DEF | none | none |
| e₁ | B, BC, BE, BF | BE | none |
| e₂ | C, BC, CD, CF | CD | none |

In particular the “two or three bits” distinction does not reflect a new order-four or order-eight factor in the finite torsion. For example B+2E=(4,1,4) is e₁ modulo 4, but the rational annihilator (2,−4,−1) evaluates to −4 on e₁, so this false positive is rejected modulo 8. Swapping the last two coordinates gives CD. At the marked label, type D on its own reduces to e₀ modulo 2 but spans a different line over Q.

## 2. Random erasure: how often two bits still lie off mark

Keep each individual profile independently with probability ρ. Use a,x,y,f for the probabilities that none of A,B,D,F respectively survive. The absence probabilities of C and E are x and y. A false positive modulo 4 at *either* unmarked coordinate requires exactly BE or exactly CD as the set of surviving types. These two events are disjoint, so the probability is

    2 a x y f (1−x)(1−y).

For one fixed unmarked target it is half of this. There is no analogous false positive modulo 4 for the marked target. In the sparse limit ρ=τ/4^r with r→∞, put z=e^(−τ/18). The type counts give a,y→z, x,f→z², so the two-target probability tends to

    2 z⁶(1−z²)(1−z).

Its unique interior maximum has z=(√217−1)/18 (differentiate z⁶(1−z)²(1+z)), i.e. τ≈4.873, and is about 3.90775%. This refinement uses the same independent profile-retention model as the one-bit false-positive calculation, without treating the actual orbit labels as unmarked.

## Archive and validation

The [October square-sum triangle packet](https://github.com/eliottcassidy2000/math/commit/3e2fd8623a5745815c033d95c4f41f75c152b8bf) keeps a simultaneous three-read configuration distinct from pairwise arithmetic tests. Here e₀ and e₁ differ even though both are single unit targets: one bit beyond mod 2 cannot be assigned uniformly without seeing which target is marked. I reread [Stanley's Theorems 2.3 and 2.4](https://math.mit.edu/~rstan/papers/snf_survey.pdf#page=3), including the exterior-power proof of invariance of gcds of minors. That supplies the integral saturation check, independent of the modular-spanning replay. No square-sum or tournament incidence identification is being made.

```js
const R=[[3,0,0],[2,1,0],[2,0,1],[1,2,0],[1,0,2],[1,1,1]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
function sig(rows){
 let d=[0,0,0];
 for(let i=0;i<rows.length;i++){
  for(const x of rows[i])d[0]=gcd(d[0],x);
  for(let j=0;j<i;j++){
   for(let a=0;a<3;a++)for(let b=0;b<a;b++)d[1]=gcd(d[1],rows[i][a]*rows[j][b]-rows[i][b]*rows[j][a]);
   for(let k=0;k<j;k++)d[2]=gcd(d[2],det(rows[i],rows[j],rows[k]));
  }
 }
 return d.filter(Boolean).map(x=>{let a=0;while(x%2===0){x/=2;a++;}return a;});
}
function span(rows,q){
 const enc=a=>a.reduceRight((s,x)=>s*q+(x%q+q)%q,0);
 const dec=x=>[x%q,Math.floor(x/q)%q,Math.floor(x/q**2)];
 let S=new Set([0]);
 for(const v of rows){
  const T=new Set();for(const i of S){const a=dec(i);for(let k=0;k<q;k++)T.add(enc(a.map((x,j)=>x+k*v[j])));}
  S=T;
 }
 return v=>S.has(enc(v));
}
const hist={},bad=Array.from({length:3},()=>[[],[],[]]),c=[2,4,8];
for(let m=0;m<64;m++){
 const rows=R.filter((_,i)=>m>>i&1);
 const name=Array.from('ABCDEF').filter((_,i)=>m>>i&1).join('');
 const s=sig(rows), r=s.map((x,i)=>x-(s[i-1]||0));
 if(r.some(x=>x>1))throw Error('higher torsion');
 hist[r]=(hist[r]??0)+1;
 const tests=c.map(q=>span(rows,q));
 for(let i=0;i<3;i++){
   const u=[0,0,0];u[i]=1;
   const exact=String(s)===String(sig(rows.concat([u])));
   for(let j=0;j<3;j++){
    if(exact&&!tests[j](u))throw Error('missed true target');
    if(!exact&&tests[j](u))bad[i][j].push(name);
   }
 }
}
const want=[[['D','CD','E','BE','DE','DF','EF','DEF'],[],[]],
 [['B','BC','BE','BF'],['BE'],[]],[['C','BC','CD','CF'],['CD'],[]]];
if(JSON.stringify(bad)!==JSON.stringify(want)||
 !([['',1],['0',6],['0,0',15],['0,0,0',29],['0,0,1',9],['0,1',3],['0,1,1',1]].every(([k,v])=>hist[k]===v)))
 throw Error('census');
console.log({hist,bad});
```
