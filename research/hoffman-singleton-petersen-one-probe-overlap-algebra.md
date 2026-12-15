# One weighted probe generates the 525-Petersen overlap algebra

The [local Petersen return certificate](https://github.com/eliottcassidy2000/math/blob/7e199ef5357e7eb098ade1f325feb68876d931ae/research/moore-petersen-completion-and-chordfree-pentagon-star.md) recovers 525 copies in Hoffman–Singleton. The copies and their pair geometry have prior literature, for example [Hafner's Hoffman–Singleton paper](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/). Here is an independent exact replay plus a separating single-probe recipe.

For distinct copies the intersection types at sizes 0,1,2,3,4,5 are respectively empty, point, edge, two-edge path, claw, pentagon. Their per-copy valencies are 96,120,120,120,20,48. Together with the diagonal, the seven intersection-size relations form a symmetric association algebra: for every base pair the number of third copies with respective intersection sizes a,b depends only on the base intersection size c. The replay checks this without choosing a transitive subgroup and gives the seven full tables p_ab^c.

Let A_j denote the adjacency matrix for distinct Petersen copies intersecting in j vertices. The weighted read **B=A₅+2A₂** (one for shared pentagon, two for shared edge, zero otherwise) generates the *entire* algebra by ordinary matrix powers over ℚ. Its eigenvalues and multiplicities are
```
eigenvalue      -22   -12   -6   -2   18   38   288
multiplicity   105    56  125  126   28   84     1
```
Thus comparing the entries of I,B,…,B⁶ recovers every intersection relation. The sparsity matters: neither pentagon overlap alone nor edge overlap alone separates all joint eigenspaces. Their coefficients 1 and 2 do. This offers a finite positive example of the [marked Gram problem](https://github.com/eliottcassidy2000/abstract-structures/blob/c54191b07a5efced36f988c8865a35b3937fbbda/abstract-concepts/marked-gram-pivot-specialization-common-finite-prime-bank.md): a weighted read can recover all relation operators in a fixed model, but only after proving the algebra closes and the probe separates its spectra.

To compute, enumerate physical six-cycles and complete each via its three opposite-pair common neighbors and their common root. Deduplicate the resulting ten-sets. Build the seven multiplication tables by scanning every pair of copies against every third. Multiplication by B on the seven relation coefficients has entry p_{5b}^c+2p_{2b}^c at row c, column b. Its exact characteristic polynomial has seven distinct integer roots, so its minimal polynomial has degree seven and the powers span. The multiplicities in the actual 525-dimensional representation come from polynomial spectral projectors: trace(B^k) is 525 times the diagonal relation coefficient in B^k. This avoids numerical eigenvalues. As a check, the fusion A₀+A₅ is strongly regular with parameters (525,144,48,36), read directly from the same tables; it identifies considerably less than B.

```js
console.log((()=>{

const bit=Array.from({length:50},(_,i)=>1n<<BigInt(i)),A=Array(50).fill(0n);
const add=(i,j)=>{A[i]|=bit[j];A[j]|=bit[i]};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const index=new Map(bit.map((x,i)=>[x,i])),vs=x=>{const u=[];while(x){let l=x&-x;x^=l;u.push(index.get(l));}return u;}, nbr=A.map(vs);

const cs=new Map;
for(let s=0;s<50;s++) {
 function dfs(x,used){
 const v=x.at(-1);if(x.length===6){
 if(A[v]&bit[s]&&x[1]<v)cs.set(used,x.slice());return;
 }
 for(const y of nbr[v])if(y>s&&!(bit[y]&used))dfs([...x,y],used|bit[y]);
 }dfs([s],bit[s]);
}
const P=new Set;
for(const [c,x] of cs){
 const hs=[0,1,2].map(i=>index.get(A[x[i]]&A[x[i+3]]));
 const root=A[hs[0]]&A[hs[1]]&A[hs[2]];
 if(root)P.add(hs.reduce((s,i)=>s|bit[i],c|root));
}
const ps=[...P], hist={},degree={}, pair=new Map;
for(let i=0;i<ps.length;i++)for(let j=0;j<i;j++){
 const K=vs(ps[i]&ps[j]), edges=K.reduce((s,a)=>s+vs(A[a]&(ps[i]&ps[j])).length,0)/2;
 let k=K.length+":"+edges;hist[k]=(hist[k]??0)+1;
}

const col=x=>x===10?6:x;
const nn=ps.length, R=ps.map(x=>Uint8Array.from(ps,y=>col(vs(x&y).length)));
const T=Array(7).fill(null),s=new Uint16Array(49);
for(let i=0;i<nn;i++)for(let j=0;j<=i;j++){s.fill(0);for(let k=0;k<nn;k++)s[7*R[i][k]+R[j][k]]++;const c=R[i][j];
 if(!T[c])T[c]=[...s];else if(T[c].some((x,i)=>x!==s[i]))return {fail:[i,j,c,[...s],T[c]]};
}

const A=T.map(row=>Array.from({length:7},(_,b)=>BigInt(row[35+b]+2*row[14+b])));
let C=A.map((row,i)=>row.map((_,j)=>BigInt(i===j))),t=[7n],co=[1n],diag=[525n];
for(let d=1;d<=7;d++){C=C.map((row,i)=>row.map((_,j)=>row.reduce((s,x,u)=>s+x*A[u][j],0n)));t[d]=C.reduce((s,row,i)=>s+row[i],0n);diag[d]=525n*C[6][6];co[d]=-Array.from({length:d},(_,i)=>co[i]*t[d-i]).reduce((a,b)=>a+b,0n)/BigInt(d);}
const roots=[];for(let x=-288;x<=288;x++)if(co.reduce((s,c)=>s*BigInt(x)+c,0n)===0n)roots.push(x);
const mult=roots.map(z=>{let q=[1n],den=1n;for(const x of roots)if(x!==z){let a=Array(q.length+1).fill(0n);for(let j=0;j<q.length;j++){a[j]-=BigInt(x)*q[j];a[j+1]+=q[j];}q=a;den*=BigInt(z-x);}return Number(q.reduce((s,c,i)=>s+c*diag[i],0n)/den);});
return {T,hist,roots,mult};

})());
```
