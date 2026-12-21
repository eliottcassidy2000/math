# Exact weighted tree relaxation for seven label vertices

In the [label-tree relaxation](https://github.com/eliottcassidy2000/math/blob/c2478b9c073c8e0d1b82a278c3f262e7323e04e6/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md), optimize the weighted spanning-tree polynomial of a simple graph on seven vertices with at most 15 edges and total weight S. The exact maximum is C S^6, where, with r=sqrt(7)−2,
```
C = (42240+9728r)/(18+12r)^6 = 0.0001664844681947013...
```
There are exactly two winning host graphs up to isomorphism: the complements of 2K3 plus an isolated vertex and of K3 disjoint union P4. They are K_{3,3,1} and the join of an independent triple with P4. Both are nonplanar. The [pentagonal-bipyramid benchmark](https://github.com/eliottcassidy2000/math/blob/3a73536b411747f7a6d38736fd0784d56e787325/research/euler-gilbreath-seven-label-pentagonal-bipyramid.md) is 0.0001605182265933192... S^6. Thus the closed label-only relaxation is 3.7169% above that constructive benchmark. This proves neither a nonplanar primal improvement nor a sharp seven-label torsion constant: the physical-cotree requirement was dropped.

## Equality hosts

For K_{3,3,1}, take common weight 2 on the 9 edges joining the triples and 2r on the 6 edges to the last vertex. For the join with P4, take weight 2 from the independent triple to the two path endpoints, weight 1+r from the independent triple to the two internal vertices, and 2r on the three path edges. Both total 18+12r. Both Laplacian cofactors are 42240+9728r, and **every** individual edge derivative is 9984+2048r. These identities follow by substituting r²=3−4r into the reduced Laplacian determinant and its single-edge increments. All trial weights are positive. Since log determinant is concave, equality of all derivatives certifies optimality.

Strictness on smaller support and uniqueness of the weights within each winner follow from strict log-determinant concavity on positive definite reduced Laplacians and injectivity of the map from simple-edge weights to that Laplacian.

## Exact exclusion of all other hosts

Every smaller graph embeds into a 15-edge host by zero weights. The six missing edges have 41 isomorphism types. The following 39 integral certificates, plus the two equality hosts, cover all 54,264 labeled six-edge subsets. For a positive trial vector with tree value Q and maximum single-edge derivative M, the determinant inequality gives the bound S^6 M^6/(6^6 Q^5). The disconnected host has tree value zero. All nonwinning bounds are strictly below 16648/100000000, which is strictly below C.

```js
const cert=[["01,02,03,45,46,56",[9043,9043,9043,4521,4521,6590,6590,6590,4521,6590,6590,6590,6590,6590,6590]],["01,02,13,24,35,46",[6893,6893,6893,6893,7343,8253,5461,6815,8253,6815,5461,7553,5936,5936,4601]],["01,02,03,12,45,46",[9191,8377,8377,6048,7524,6857,6857,6048,7524,6857,6857,5856,5337,5337,2952]],["01,02,13,23,45,46",[6048,7524,6857,6857,6048,7524,6857,6857,7524,6857,6857,7524,6857,6857,2952]],["01,02,13,24,34,56",[7749,7749,6126,6126,7749,7749,6126,6126,7749,6126,6126,6126,6126,6126,6126]],["01,02,13,24,35,45",[7226,7226,8643,5119,7226,8643,7226,5119,8643,7226,5119,7226,5119,5119,5119]],["01,02,03,14,45,56",[8765,9640,8089,6291,6291,7230,7230,4211,7273,6317,5030,7273,6317,5030,5011]],["01,02,03,12,34,56",[8025,8642,8642,7437,7437,6303,6303,7437,7437,6303,6303,6303,6303,3563,3563]],["01,02,03,12,34,45",[8932,8932,7735,7557,8261,6577,5470,7557,8261,6577,5470,6073,6073,3940,2587]],["01,02,03,14,25,46",[8932,7735,8932,7557,6073,7557,6073,5470,8261,6577,6639,5470,5286,5562,3878]],["01,02,03,14,45,46",[10099,8515,8515,6667,6667,6667,6667,3564,8515,5512,5512,8515,5512,5512,3564]],["01,02,03,14,25,36",[8333,8333,8333,6944,6944,6944,6944,6944,6944,6944,6944,6944,4167,4167,4167]],["01,02,03,14,25,45",[9416,9416,7250,7993,5782,7993,5782,5782,7993,5782,7053,7053,3831,4435,4435]],["01,02,03,12,13,45",[8509,8509,8158,8509,8509,8158,6554,6836,6836,6554,6836,6836,6554,1322,1322]],["01,02,03,12,14,56",[8158,8509,8509,8158,8509,8509,6554,6554,6836,6836,6554,4079,4079,4079,4079]],["01,02,03,14,24,56",[8158,8509,8509,6554,6554,6836,6836,6554,6836,6836,8158,4079,4079,5752,5752]],["01,02,03,12,34,35",[8333,8333,8333,9083,7400,7400,4725,9083,7400,7400,4725,7583,3400,3400,3400]],["01,02,03,12,14,35",[8333,8333,8333,9083,9083,7583,7400,6178,7400,6178,7400,4725,4622,3400,1947]],["01,02,03,14,15,26",[8333,8333,8333,9083,7583,9083,4725,7400,7400,6178,6178,4725,3400,4622,4622]],["01,02,03,14,24,35",[8333,8333,8333,6178,7400,7400,6178,7400,7400,6178,9083,4725,6306,4805,1947]],["01,02,03,14,24,45",[9623,9623,7044,6667,6667,6667,6667,6667,6667,6667,9623,5178,2600,7044,2600]],["01,02,03,04,12,56",[11034,11034,6722,6722,6584,6584,6722,6722,6584,6584,5024,4921,4921,4921,4921]],["01,02,03,04,15,56",[11285,11285,6667,6667,6667,6667,4873,4873,6857,5191,4873,6857,5191,6857,5191]],["01,02,03,12,14,25",[8333,8333,8333,8333,8333,8333,8333,8333,8333,5556,5556,2778,5556,2778,2778]],["01,02,03,14,15,24",[8333,8333,8333,8333,8333,8333,5556,8333,5556,8333,5556,2778,5556,5556,2778]],["01,02,03,12,13,24",[8339,8327,8327,8339,8327,8327,8339,8327,8327,8339,5549,5549,2770,2770,39]],["01,02,03,12,14,34",[8339,8327,8327,8339,8327,8327,8339,8339,5549,5549,5549,5549,5549,5549,39]],["01,02,03,12,13,23",[8327,8327,8327,8327,8327,8327,8327,8327,8327,8327,8327,8327,24,24,24]],["01,02,03,04,15,26",[11111,11111,7676,5994,5994,7676,5994,5994,7676,4680,5994,5994,5994,5994,2121]],["01,02,03,04,12,35",[11111,11111,7676,5994,7676,5994,7676,5994,7676,5994,5994,5994,5994,4680,438]],["01,02,03,04,12,34",[10993,10993,7778,7778,5863,5863,7778,7778,5863,5863,5863,5863,5863,5863,1]],["01,02,03,04,15,16",[11111,11111,8333,8333,8333,3889,3889,6667,6667,3889,6667,6667,6667,6667,1111]],["01,02,03,04,15,25",[11111,11111,6667,6667,6667,6667,6667,6667,6667,3889,8333,3889,8333,3889,2778]],["01,02,03,04,12,15",[11111,11111,8333,8333,8333,6667,6667,6667,6667,3889,6667,3889,6667,3889,1111]],["01,02,03,04,12,13",[10892,10892,8578,8089,8089,6822,6822,6433,6433,6822,6433,6433,3631,3631,1]],["01,02,03,14,24,34",[8578,8089,8089,6822,6822,6433,6433,6822,6433,6433,6433,6433,8089,8089,1]],["01,02,03,04,05,16",[16667,6667,6667,6667,6667,5000,5000,5000,6667,5000,5000,6667,5000,6667,6667]],["01,02,03,04,05,12",[16667,6667,6667,6667,6667,6667,6667,6667,6667,5000,5000,5000,5000,5000,5000]],["01,02,03,04,05,06",[6667,6667,6667,6667,6667,6667,6667,6667,6667,6667,6667,6667,6667,6667,6667]]];
const E=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E.push(""+i+j);
const top=["01,02,12,34,35,45","01,02,12,34,35,46"];
const covered=new Set();
function perm(a,b,miss){
 if(!b.length){covered.add(miss.map(s=>[a[+s[0]],a[+s[1]]].sort().join("")).sort().join());return;}
 for(const i of b)perm([...a,i],b.filter(j=>j!==i),miss);
}
for(const m of top.concat(cert.map(x=>x[0]))){
 const before=covered.size;perm([],Array.from({length:7},(_,i)=>i),m.split(","));
 if(before===covered.size)throw Error("duplicate host");
}
if(covered.size!==54264||cert.length!==39)throw Error("census");
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,k)=>s+(k%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,j)=>j!==k))),0n);}
function tau(F,W){
 const A=Array.from({length:6},()=>Array(6).fill(0n));
 F.forEach(([i,j],k)=>{i=+i;j=+j;const x=BigInt(W[k]);A[i][i]+=x;
 if(j<6){A[j][j]+=x;A[i][j]-=x;A[j][i]-=x;}});
 return det(A);
}
for(const [miss,W] of cert){
 const F=E.filter(e=>!miss.split(",").includes(e)),Q=tau(F,W);
 if(!Q){
  const reach=new Set(["0"]);for(let k=0;k<7;k++)for(const [i,j] of F){
   if(reach.has(i))reach.add(j);if(reach.has(j))reach.add(i);}
  if(reach.size===7)throw Error("wrong zero");
  continue;
 }
 let M=0n;for(let j=0;j<F.length;j++){const v=W.slice();v[j]++;
  const d=tau(F,v)-Q;if(d>M)M=d;}
 if(M**6n*100000000n>=16648n*6n**6n*Q**5n)throw Error("bound "+miss);
}
const U=100000000n,lo=64575131n,hi=64575132n;
if(!((lo+2n*U)**2n<7n*U**2n&&7n*U**2n<(hi+2n*U)**2n&&
 (42240n*U+9728n*lo)*U**5n*100000000n>16648n*(18n*U+12n*hi)**6n))
 throw Error("winning rational lower bound");
```

In the torsion model S≤m/2+O(1). The resulting upper coefficient in m^6 is C/64; the pentagonal prism provides a lower coefficient of 0.0001605182265933192.../64. The next step is to price the common signed minors rather than only label trees on the two winning hosts.

## Exact planar label-graph maximum

Using 16051 rather than 16648 in the strict upper-bound test excludes every host apart from the following seven. The first six have the stated K3,3 subgraphs:
```
missing edges        K3,3 shores
01,02,12,34,35,45    126 | 345
01,02,12,34,35,46    012 | 456
01,02,03,45,46,56    123 | 456
01,02,13,24,35,46    135 | 246
01,02,03,12,45,46    123 | 456
01,02,13,23,45,46    123 | 456
01,02,13,24,34,56    none (pentagonal bipyramid)
```
Skip the final five rows of this table in the certificate loop (the first two are already outside it). Euler's bipyramid optimum strictly exceeds 16051/100000000, as already follows from sqrt(10)>3.16227766. Every simple planar graph on seven vertices extends to a triangulation on the same vertices, with zero new weights if necessary. Thus the bipyramid is the unique optimal planar **label host**. Nonplanar label hosts still require the physical cotree test.
