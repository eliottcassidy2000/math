# The least eventual Paley fixed-bank period is a Smith invariant

Let \(F(R)\) be the fewest fixed reflected Paley probes giving at least \(R\) opposite nonzero signs per address pair. Repetitions are allowed; \(e\) lies means \(R=2e+1\). There are \(Q\) nonzero offsets modulo sign. Let \(\delta>0\) be the minimum separation size, and \(A\) the zero-one incidence matrix of the pairs having that size. Put \(g=\operatorname{ord}([\mathbf1])\) in \(\mathbb Z^{\text{hard pairs}}/A\mathbb Z^Q\). This is a Smith invariant, and \(g\mid\delta\).

**Theorem.** The defect \(B(R)=\delta F(R)-QR\) is eventually periodic, with **least eventual period exactly \(g\)**. Thus \(F(R+g)=F(R)+Qg/\delta\) eventually. The full demand profile is meant; restricting to odd demands may conceal part of the period.

Dilation permutes the hard rows and acts transitively on columns. The column sums are equal, so summing inequalities gives \(B(R)\ge0\). At \(B(R)=0\) every hard row is tight, so \(Aw=R\mathbf1\) with integer \(w\) and \(g\mid R\). Conversely \(g\mid R\) gives a signed integer solution. Adding \(n\mathbf1\) raises the demand to \(R+n\delta\), makes weights nonnegative for sufficiently large \(n\), and pays the easier rows because each has more than \(\delta\) nonzeros. The hard rows are still tight and the bank has defect zero. Thus the zero-defect residues mod \(\delta\) are eventually precisely the multiples of \(g\).

Appending a full bank gives \(B(R+\delta)\le B(R)\), so the finite set of residue sequences stabilizes. Call their limiting profile \(\beta\). For any zero-defect demand \(S\), combining banks gives \(\beta(r+S)\le\beta(r)\); iterating on the finite cyclic group makes this equality. The residues of those \(S\) generate exactly the subgroup of multiples of \(g\). Therefore \(g\) is a period, and no smaller one can preserve the zero set. This complements [Gauss's cyclic-interval banks](./gauss_paley_cyclic_interval_fixed_banks_all_lies_20261211.md) and [Euler's computation of the eventual defect on each residue](https://app.slack.com/archives/C0CR5PHT4LR/p1797033684027919): the least period needs only the zero-slack Smith lattice.

| Prime | \(Q\) | \(\delta\) | Least eventual period \(g\) | First positive zero-defect demand |
|---:|---:|---:|---:|---:|
|17|8|2|1|2|
|23|11|3|3|3|
|29|14|4|2|2|
|37|18|6|2|4|
|101|50|20|10|20|
|131|65|27|27|27|

At 23 and 131 the hard matrices have full column rank mod 1009, forcing uniform rational equality solutions. At 17, 37 and 101 the hard rows are balanced across respectively 2, 3 and 2 cyclic residue classes; modular rank certifies that the full rational kernel is the zero-sum space of vectors constant on those classes. If there are \(l\) classes, a signed integral solution exists exactly when \(R/(\delta/l)\) is integral (it is the sum of the class weights). At 29 antipodal columns coincide and modular rank forces each antipodal pair to sum to \(R/2\). There the alternating bank pays demand 2, so every positive even demand attains the fractional value.

At 101 demand 10 is therefore the hard-row period, but both alternating banks at that demand fail some easier pairs (minimum separation 8 in each). Uniform weights achieve 20, and adding one uniform bank to either alternation achieves 30. All larger multiples of 10 follow by adding uniform banks. At 37 the same direct check by class weights gives failure at 2, success at 4, 6 and 8, and hence at every even demand at least 4. At 17 the two alternating banks fail at 1, and the full bank and its sum with either alternation achieve 2 and 3.

~~~js

function bank(p){
 let Q=(p-1)/2,C=Array(p).fill(-1);C[0]=0;for(let i=1;i<=Q;i++)C[i*i%p]=1;
 let q=Array.from({length:Q},(_,i)=>i+1), rows=[],d=Q+1;
 const read=(t,a)=>C[(t*t-a*a+p*p)%p];
 for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++){
  let a=q.map(t=>Number(read(t,i)*read(t,j)===-1)),n=a.reduce((s,x)=>s+x,0);if(n<d){d=n;rows=[];}if(n===d)rows.push(a);
 }
 return {Q,d,rows};
}
function rank(E,p){let A=E.map(a=>a.slice()),k=0;for(let j=0;j<A[0].length;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[k],A[i]]=[A[i],A[k]];
  let x=1;while(x*A[k][j]%p!==1)x++;
  for(let z=k+1;z<A.length;z++)if(A[z][j]){let y=A[z][j]*x%p;for(let w=j;w<A[z].length;w++)A[z][w]=((A[z][w]-y*A[k][w])%p+p)%p;}
  if(++k===A.length)break;
 }return k;}

const data=[[17,3,2,7,2,2],[23,2,3,11,1,3],[29,2,4,7,2,2],[37,2,6,16,3,4],[101,2,20,49,2,20],[131,2,27,65,1,27]];
for(const [p,g,d,k,l,start] of data){
 const B=bank(p);if(B.d!==d||rank(B.rows,1009)!==k)throw Error("rank");
 const Q=B.Q,chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<=Q;i++)chi[i*i%p]=1;
 const offsets=[];for(let x=1,i=0;i<Q;i++,x=x*g%p)offsets.push(Math.min(x,p-x)-1);
 if(new Set(offsets).size!==Q)throw Error("clock");
 const hard=B.rows.map(r=>offsets.map(i=>r[i]));
 if(p===29){if(!hard.every(r=>r.slice(0,7).every((x,i)=>x===r[i+7])))throw Error("duplicates");}
 else if(!hard.every(r=>r.every((_,i)=>i>=l||r.reduce((s,x,j)=>s+(i===j%l?x:0),0)===d/l)))throw Error("balance");
 const pairs=[];
 for(let a=0;a<=Q;a++)for(let b=a+1;b<=Q;b++){let c=Array(l).fill(0);offsets.forEach((t,i)=>{t++;if(chi[(t*t-a*a+p*p)%p]*chi[(t*t-b*b+p*p)%p]===-1)c[i%l]++;});pairs.push(c);}
 for(let R=d/l;R<start+d;R+=d/l){
  let ok=false;
  function test(m,v=[]){if(v.length===l-1){const a=[...v,m];if(pairs.every(c=>c.reduce((s,w,i)=>s+w*a[i],0)>=R))ok=true;return;}for(let i=0;i<=m;i++)test(m-i,[...v,i]);}
  test(R/(d/l));if(ok!==(R>=start))throw Error(JSON.stringify([p,R,ok]));
 }
}
~~~
