# Unmarked gauge deletion: a clone operator and the first characteristic-two failures

The [integral palette deletion spectrum](https://github.com/eliottcassidy2000/math/commit/5af0428b248de68f260f26fb0af8fbfce1e0cea8) leaves open the gauge prime for **unmarked** switching classes. A gauge-invariant clone gives a different integral identity. It proves split single-deletion at large gauge primes, but there is no universal saturation theorem at the gauge prime: the full stack already loses a direction at order four in characteristic two.

## Clone without choosing a gauge

A board has skew gains g_ij in F_p, and switching changes them by potentials on vertices. Given an anchor v, add a twin v' with the same incidences toward old vertices, and gain zero on vv'. This is defined on switching classes: if the gauge changes, give v' the same potential as v. Let C sum this insertion over every anchor, retaining multiplicity; let D_r delete r vertices in every way. On grade m,
\[
              D_r C=C D_r+(2m-r+1)D_{r-1}.
\]
Indeed, deleting neither twin gives C D_r. Deleting exactly one gives \(2(m-r+1)\) copies for each original (r−1)-subset deleted. Deleting both leaves \(r-1\) choices of anchor in that original (r−1)-subset. No gauge choices or denominators occur. In particular [D_1,C]=2m on grade m.

Over Z_p for p>2m−2 this proves split surjectivity of D_1:V_m→V_(m−1) at the gauge prime. Work first in positive degrees and set deletion of the last vertex to zero (the empty-board functional is handled separately). If v is primitive of degree k≥1, write J for the number of clones applied. Then
\[
 D_1 C^Jv=J(2k+J-1)C^{J-1}v .
\]
It is the summed commutator along the intermediate grades. By induction the lower grade splits into the strings from its primitive degrees, and each coefficient is a unit throughout the range; lift each string by one C and divide by its displayed unit, leaving a new primitive complement. This also agrees with the rational ranks. The empty-board deletion is redundant over this ring in m≥2, since D_(m−1) is m times it. In contrast to uniform star insertion, the clone reaches the gauge prime itself, though only in the displayed large-prime range.

## Obstruction and exact small-bank results

In characteristic two the number of odd-sum triangles in any four-vertex two-graph is even (the sum over its four triangles uses each edge twice). There are two switching classes at size three, distinguished by the triangle sum, and three at size four, with respectively 0,2,4 odd triangles. Thus the one-vertex deletion matrix has rows (4,2,0) and (0,2,4), both zero mod 2. Deleting two or three vertices also yields even multiplicities, and the empty card contributes one dimension. The full integral nonzero Smith factors are (1,2), so even *all* positive depths cannot recover the rational quotient integrally at this gauge prime.

Exact finite replay gives the following table; the “shortest” depths are for recovering the rational quotient modulo the gauge prime, not for reconstruction of individual boards.

| gauge p | order m | source classes | rational rank | stacked rank mod p | shortest successful depths |
|---:|---:|---:|---:|---:|:---|
|2|4|3|2|1|none|
|2|5|7|3|3|1|
|2|6|16|7|6|none|
|2|7|54|16|16|1,2,4|
|3|3|2|1|1|3|
|3|4|4|2|2|1|
|3|5|14|4|4|1|
|3|6|120|14|14|1,3|

At p=2,m=6 the single lost nonunit Smith factor has valuation one again. At p=3,m=6 the 3-depth repairs the two missing mod-3 directions of D_1, even though the ordinary (not switching-quotiented) ternary board has a different bank. All entries are local linear information, not a Ulam reconstruction claim or a global shtuka.

## Exact finite replay

Fix vertex zero as a gauge anchor, so its incident gains vanish. Every labeled switching class then has one representative with \(\binom{m-1}2\) remaining independent gains. Enumerate vertex-permutation orbits using adjacent transpositions, regauge whenever the anchor changes, and form deletion matrices by literal subsets. The Smith histogram records the number of pivots at each p-adic valuation; the tested histograms already exhaust the known rational rank.

~~~js
function gaugeData(p,max){
 let L=[];
 for(let n=0;n<=max;n++){
  let edges=[],ix=Array.from({length:n},()=>Array(n).fill(-1));
  for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=edges.length;edges.push([i,j]);}
  let q=p**edges.length,seen=new Int32Array(q).fill(-1),reps=[],id=Array.from({length:n},(_,i)=>i),w=edges.map((_,i)=>p**i);
  let mod=x=>(x%p+p)%p;
  function read(z,pi,E=edges){
   function g(i,j){if(i===j||!i||!j)return 0;let a=Math.floor(z/w[ix[i][j]])%p;return i<j?a:-a;}
   let out=0,jj=0;
   for(let [i,j] of E)out+=mod(g(pi[i],pi[j])-g(pi[0],pi[j])+g(pi[0],pi[i]))*p**jj++;
   return out;
  }
  for(let z=0;z<q;z++)if(seen[z]<0){let j=reps.length;reps.push(z);seen[z]=j;let queue=[z];
   for(let x of queue)for(let i=0;i+1<n;i++){let pi=id.slice();[pi[i],pi[i+1]]=[pi[i+1],pi[i]];let y=read(x,pi);if(seen[y]<0){seen[y]=j;queue.push(y)}}
  }
  L.push({n,edges,seen,reps,read});
 }
 function rank(A,p){A=A.map(r=>r.slice());let r=0,mod=x=>(x%p+p)%p;for(let j=0;j<(A[0]?.length??0)&&r<A.length;j++){let k=r;while(k<A.length&&!mod(A[k][j]))k++;if(k===A.length)continue;[A[k],A[r]]=[A[r],A[k]];let u=1;while(mod(A[r][j]*u)!==1)u++;for(let i=r+1;i<A.length;i++)if(mod(A[i][j])){let v=mod(A[i][j]*u);for(let h=j;h<A[0].length;h++)A[i][h]=mod(A[i][h]-v*A[r][h]);}r++;}return r;}
function profile(A,p,h=6){let Q=p**h,r=0,H=[];A=A.map(T=>T.slice());for(let v=0;v<h;v++){let old=r;while(r<A.length&&r<A[0].length){let i=r,j=r;outer:for(;i<A.length;i++)for(j=r;j<A[0].length;j++)if(A[i][j]%p)break outer;if(i>=A.length)break;[A[i],A[r]]=[A[r],A[i]];for(let T of A)[T[j],T[r]]=[T[r],T[j]];let a=A[r][r],b=Q,x=1,y=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}for(i=r+1;i<A.length;i++){let m=(A[i][r]*x%Q+Q)%Q;for(j=r+1;j<A[0].length;j++)A[i][j]=((A[i][j]-m*A[r][j])%Q+Q)%Q;A[i][r]=0;}r++;}H.push(r-old);Q/=p;for(let i=r;i<A.length;i++)for(let j=r;j<A[0].length;j++)A[i][j]/=p;}return H;} let ranks=[];
 for(let m=1;m<=max;m++){let M={};
  for(let j=0;j<m;j++){
   let A=Array.from({length:L[j].reps.length},()=>Array(L[m].reps.length).fill(0));
   for(let mask=0;mask<1<<m;mask++){let pi=Array.from({length:m},(_,i)=>i).filter(i=>mask>>i&1);if(pi.length!==j)continue;
    L[m].reps.forEach((z,s)=>{let a=L[m].read(z,pi,L[j].edges);A[L[j].seen[a]][s]++})}
   M[m-j]=A;
  }
  let min=m+1,banks=[];for(let b=0;b<1<<m;b++){let S=Object.keys(M).map(Number).filter(i=>b>>(i-1)&1);if(S.length>min)continue;if(rank(S.flatMap(i=>M[i]),p)===L[m-1].reps.length){if(S.length<min){banks=[];min=S.length}banks.push(S)}} 
  ranks.push({m,banks,V:L[m].reps.length,Fp:Object.values(M).map(A=>rank(A,p)),stack:rank(Object.values(M).flat(),p),smith:profile(Object.values(M).flat(),p),rational:L[m-1].reps.length});
 }
 return {p,ranks};
}
console.log(JSON.stringify([gaugeData(2,7),gaugeData(3,6)]));
~~~
