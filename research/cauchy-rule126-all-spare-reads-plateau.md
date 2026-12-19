# The Rule 126 spare-read plateau holds at every budget

For the local interpolation error envelope used in the Rule 126 strip work, let B be any finite bank of distinct nonnegative integer offsets and let e≥1 be the number of corrupt reads allowed. With at least 2e+6 reads, the optimal limiting constant is the same as at 2e+4: adding *any number* of spare reads cannot improve it. More generally the following classification holds for every budget |B|≥2e+4.

Put s=2e−2, r=ρ/θ in (1.63203,1.63205), and, for a<b<c, write
`G(a,b,c)=r^a/((b-a)(c-a))+r^b/((b-a)(c-b))+r^c/((c-a)(c-b))`.
Then the minimum constant is r^s G(2,3,8). A bank is optimal **iff** it contains the prefix {0,…,s−1} and the shift by s of one of the six sets
`{0,1,2,3,8,x}, x∈{5,6,7,9,10,11}`.
All other offsets are arbitrary. This extends [the six one-spare seeds](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) and independently explains the two-spare plateau of [Hardy](https://github.com/eliottcassidy2000/math/blob/0052779495926d4187111a6085adab1ff63dc456/research/hardy-rule126-two-spare-read-plateau.md) and [Euler](https://github.com/eliottcassidy2000/math/blob/68502767b32b45732994229a8b3831877ac1c1b4/research/euler-rule126-two-spare-plateau-unbounded-banks.md).

## Two deletion pairs explain the whole plateau

At cost threshold C, make a 3-uniform hypergraph of triples with G≤C. The bank succeeds at threshold C exactly when no 2e vertices of the bank hit every hyperedge: the shared good set can lose any 2e reads, and, by the interpolation duality in the one-spare study, its cost is its cheapest remaining triple.

For one outlier put C=G(2,3,8). The certificate below gives three global facts:
1. Every triple strictly below C meets {0,1}. The only equality triple is {2,3,8}. Therefore deleting 0 and 1 proves the lower bound and forces the equality triple in every winning bank.
2. If a bank omits 0 or 1, deleting the other (if present) and 8 hits all affordable triples. Thus both offsets 0 and 1 are forced.
3. Every affordable triple meets {0,8} or meets {5,6,7,9,10,11}. Thus a winning bank must include one member from the latter set, or deleting 0 and 8 defeats it. The six resulting cores all survive every two deletions, and survival is monotone under adding offsets. This is a transversal argument, not a census whose size grows with the read budget.

For e outliers, delete the smallest s offsets and let a≥s be the minimum of the remaining bank. Another two deletions can enforce at least the one-outlier optimum after translating by −a. Since translation multiplies G by r^a, optimality at r^s C forces a=s, the exact prefix, and an optimal one-outlier tail. Conversely, each translated six-offset core with that prefix is already feasible by the one-spare prepend theorem, and adding offsets preserves feasibility. This proves the exact classification for arbitrary surplus.

## Exact certificate

No triple with largest offset M≥14 is affordable: its last term is at least r^M/M², above C at 14 and increasing thereafter. The rest takes 364 triple comparisons, 51 affordable triples including the equality case, and 90 deletion tests for the six cores. The inequalities use the rational bracket from the one-spare study.

~~~js
const D=100000n,L=163203n,U=163205n;
function g(a,b,c,R){
 const A=BigInt(b-a),B=BigInt(c-b),C=A+B;
 return [R**BigInt(a)*D**BigInt(c-a)*B+
         R**BigInt(b)*D**BigInt(c-b)*C+R**BigInt(c)*A,
         A*B*C*D**BigInt(c)];
}
const lt=([a,b],[c,d])=>a*d<c*b;
const lo=g(2,3,8,L),hi=g(2,3,8,U);
const extra=[5,6,7,9,10,11], T=[];
function check(ok,msg){if(!ok)throw Error(msg);}
check(lt(hi,[L**14n,196n*D**14n])&&L*196n>D*225n,"tail");
for(let c=2;c<14;c++)for(let b=1;b<c;b++)for(let a=0;a<b;a++){
 const t=[a,b,c], base=t.join()==="2,3,8";
 if(!base && lt(hi,g(a,b,c,L)))continue;
 if(!base){
   check(lt(g(a,b,c,U),lo),"unseparated "+t);
   check(t.includes(0)||t.includes(1),"strict cover");
 }
 check(t.includes(0)||t.includes(8)||t.some(x=>extra.includes(x)),"second cover");
 T.push(t);
}
for(const x of extra){
 const S=[0,1,2,3,8,x];
 for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)
  check(T.some(t=>t.every(y=>S.includes(y)&&y!==S[i]&&y!==S[j])),"seed");
}
check(T.length===51,"affordable-count");
~~~

Scope: fixed-offset limiting local envelope, not a lower bound for realized Rule 126 errors, a prime-gap assertion, or a Rule 30 result. The reusable template is a weighted hypergraph at a critical threshold: find a small transversal just below the critical weight, then classify the minimal banks that raise its transversal number. It avoids extending the probe-budget census one spare at a time.
