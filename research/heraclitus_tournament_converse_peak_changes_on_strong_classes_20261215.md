# The converse ratio peaks at five, unless strong connectivity is required

The [Holtz port-pipeline archive](../05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md) already proves the all-class peak globally. Here we give an independent signed-orbit replay and show exactly how restricting the sampling universe changes the cutoff: **strong tournament classes instead peak at six.** Neither peak follows from the unit-ball volume or the modular sphere.

Let U_n count all tournament isomorphism classes and S_n those fixed by converse. Nontrivial converse pairs number (U_n−S_n)/2. Among orders with positive nontrivial-pair count, maximizing S_n/[(U_n−S_n)/2] is equivalent to maximizing the share S_n/U_n. In the all-class universe the ratio is undefined at orders 1 through 3, not zero, because all the classes there are fixed. At order five it is 8/2=4, equivalent to a 2/3 share of all classes or a 4/5 share of converse orbits.

The count eight has a concrete explanation. All six strong classes at order five are self-converse. Among the six reducible classes only the all-singleton word and singleton–directed-triangle–singleton are fixed. The other four classes are the opposing orders of a strong tournament on four plus a singleton, or the triangle at one end alongside the two singletons. The component ordering here is intrinsic because a tournament's strongly connected components are totally ordered by all cross arcs.

For strong classes write A_n for their total and B_n for their self-converse count. If U(x) is the ordinary all-class series including the empty class, ordered component lists imply U(x)=1/(1−A(x)). A reversing-fixed component list is a sequence paired with its reversed converse, with an optional strong fixed middle component. Consequently S(x)=U(x²)(1+B(x)). The replay below counts A_5=B_5=6, and A_6=35, B_6=9, so for strong classes the first nontrivial pairs occur at six and the ratio is 9/13.

## Global cutoff and exact finite counts

Every fixed class has a reversing involution. A reversing permutation has even order, and its square is a tournament automorphism. An automorphism cannot have even order since its involution power would reverse the arc of any exchanged pair. Thus raising the reversing permutation to its odd half-order gives an involution. It has at most one fixed vertex. With m transposed pairs and ε∈{0,1} fixed vertices, there are m²+εm independent choices of arc orbits under a fixed such reversal. Each class can be represented under this one named involution by conjugation of labels. Hence S_n≤2^(m²+εm), whereas U_n≥2^binom(n,2)/n!. The resulting share bound is n!·2^−floor((n−1)²/4). At n=12 it is less than 2/3, and thereafter decreases by the successive factor (n+1)/2^floor(n/2).

For the strong-class denominator, a random labeled tournament failing strong connectivity has a nonempty proper set with all cross arcs directed one way. The union bound is at most n/2^(n−2)+2^(4−n): sets of size one or n−1 contribute the first term; all other sets have at least 2(n−2) cross edges. At n≥13 this is less than 1/10. Thus B_n/A_n is at most (10/9)n!·2^−floor((n−1)²/4), less than 1/8 already at n=13 and decreasing, well below 9/35. The exact finite check establishes that every order 7–12 is also strictly below 9/35.

```js
const fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v};
function* parts(n,lo=1,a=[]){
 if(!n){yield a;return}for(let d=lo;d<=n;d++)yield* parts(n-d,d,[...a,d]);
}
function counts(n){
 let totals=[0n,0n];
 for(const part of parts(n)){
  let p=[],base=0,central=1n,last=0,mult=0;
  for(const k of part){
   for(let i=0;i<k;i++)p.push(base+(i+1)%k);
   base+=k;mult=k===last?mult+1:1;last=k;central*=BigInt(k*mult);
  }
  const seen=new Set(),free=[0,0],ok=[true,true];
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
   if(seen.has(n*a+b))continue;
   let u=a,v=b,l=0;
   do{
    seen.add(n*Math.min(u,v)+Math.max(u,v));u=p[u];v=p[v];l++;
   }while(!((u===a&&v===b)||(u===b&&v===a)));
   for(let twist=0;twist<2;twist++)
    if((+(u===b)+twist*l)%2)ok[twist]=false;else free[twist]++;
  }
  for(let twist=0;twist<2;twist++)if(ok[twist])
   totals[twist]+=(fac(n)/central)*(1n<<BigInt(free[twist]));
 }
 return totals.map(v=>v/fac(n));
}
let U=[1n],S=[1n],A=[0n],B=[0n];
for(let n=1;n<=12;n++){
 const [u,s]=counts(n);U.push(u);S.push(s);
 A.push(u-A.reduce((t,x,i)=>t+(i>0?x*U[n-i]:0n),0n));
 let b=s;
 for(let j=1;j<=n/2;j++)b-=U[j]*(2*j===n?1n:B[n-2*j]);
 B.push(b);
 if(n===5&&!(u===12n&&s===8n&&A[n]===6n&&b===6n))throw n;
 if(n===6&&!(A[n]===35n&&b===9n))throw n;
 if(n>=4&&n!==5&&3n*s>=2n*u)throw n;
 if(n>=7&&35n*b>=9n*A[n])throw n;
}
```

The meaning of the two orbit sums is conventional Burnside and twisted Burnside (see [Eplett's enumeration of self-converse tournaments](https://doi.org/10.4153/CMB-1979-004-6)). A closed unordered-edge orbit forces an orientation reversal on endpoint swap, with an additional reversal per step in the twisted case; if the return is consistent it supplies two orientations. Along one ordinary isomorphism class the twisted sum contributes one precisely for a converse-fixed class and otherwise zero. The change from five to six is a genuine denominator effect, not a change in the reversal operation.
