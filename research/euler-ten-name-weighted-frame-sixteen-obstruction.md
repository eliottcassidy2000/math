# Sixteen cuts cannot cancel the quadratic mode on ten names

This extends the [14-state exclusion](euler-ten-name-weighted-slab-frame-fifteen-lower-bound.md) and the independently reported 15-state exclusion. With unrestricted positive weights, the ten-name optimum lies between **17 and 18**, since [Paley supplies 18](paley-conference-balanced-start-tight-frame-fourth-mode.md).

For each support cut let y=(27/2)w. Let G join cuts whose absolute spin inner product is 6. The tight frame equations give (3I+A_G)y=3·1 and Σy=27/2. Put δ_i=1−y_i≥0. For 16 support cuts, Σδ=5/2 and d_i=3δ_i+Σ_(j~i)δ_j≤5/2+2δ_i<9/2. Thus degrees are at most four, and 2|E|=Σ(3+d_i)δ_i≤35/2 gives at most eight edges. Every connected component matrix 3I+A is positive definite. Indeed the part of the adjacency quadratic form that can be negative is across opposite signs of the vector, and the cross matrix has Frobenius norm at most √8. Hence the quadratic form of A is at least −√8 times the squared vector norm.

The exact component replay below leaves only four possibilities, with isolates added to total 16. In every case a pair of coordinate names must be separated by total y-weight 15/2.

1. Five separate edges and six isolates: if a edge rows and b isolate rows separate a pair, 3a+4b=30; hence b=0,3,6. The six-bit isolated columns have at most two classes up to complement, since between distinct classes distances must be odd, and parity is well-defined modulo complement. Each literal isolated column is used at most twice: if distinct names give the same isolated column, all ten other rows must separate them. Thus at most eight coordinate names fit.
2. One edge, a 5-cycle and nine isolates: 15a+12b+20c=150 forces b=0 or 5, so all five cycle cuts would be identical up to sign.
3. One edge, K4 and ten isolates: 3a+2b+4c=30 forces a even, so the two edge cuts would be identical up to sign.
4. One seven-edge six-vertex component and ten isolates: its weights in units of 1/8 are (7,3,4,4,5,5) with the vertex order returned by the replay. The six-cut separation masks must all have weighted sum 4 mod 8, but no two distinct allowable masks XOR to another allowable mask. Translating one column to zero then leaves room for at most one other distinct column. Equal columns are also impossible, since a zero mask is not allowed. The last three-cut XOR relation is the extra register that the overlap graph didn't retain.

## Exact replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d);
const sub=(x,[a,b])=>add(x,[-a,b]);
const mul=([a,b],[c,d])=>F(a*c,b*d);
const div=([a,b],[c,d])=>F(a*d,b*c);
const nrm=G=>{
 const d=G.map(r=>r.reduce((a,b)=>a+b,0)),D=[...d].sort((a,b)=>a-b);
 let min=Infinity;
 function f(p,k,v){if(p.length===G.length){min=Math.min(min,v);return}
 for(let i=0;i<G.length;i++)if(d[i]===D[p.length]&&!(k>>i&1)){
 let a=v;for(const j of p)a=2*a+G[i][j];f([...p,i],k|(1<<i),a);
 }}
 f([],0,0);return G.length+":"+min;
};
const solve=G=>{
 const n=G.length,A=G.map((r,i)=>[...r.map((x,j)=>F(BigInt(x+3*(i===j)))),F(3n)]);
 for(let i=0;i<n;i++){for(let j=i+1;j<n;j++)if(A[j][i][0]){const a=div(A[j][i],A[i][i]);for(let k=i;k<=n;k++)A[j][k]=sub(A[j][k],mul(a,A[i][k]));}}
 const y=[];for(let i=n-1;i>=0;i--){let x=A[i][n];for(let j=i+1;j<n;j++)x=sub(x,mul(y[j],A[i][j]));y[i]=div(x,A[i][i]);}return y;
};
let G=[[[0]]];const counts=[],types=[];
for(let e=1;e<=8;e++){
 const M=new Map();
 for(const g of G){
 const n=g.length,d=g.map(r=>r.reduce((a,b)=>a+b,0));
 for(let i=0;i<n;i++)if(d[i]<4)for(let j=i+1;j<=n;j++)if(j===n||(!g[i][j]&&d[j]<4)){
 const A=g.map(r=>j===n?[...r,0]:[...r]);if(j===n)A.push(Array(n+1).fill(0));A[i][j]=A[j][i]=1;
 M.set(nrm(A),A);
 }}
 G=[...M.values()];counts.push(G.length);
 for(const g of G){const y=solve(g),D=sub(F(BigInt(g.length)),y.reduce(add,F(0n)));if(y.every(a=>a[0]>0n)&&D[0]*2n<=5n*D[1])types.push({g,y,D,e});}
}
const out=[];
function walk(i,D,v,p){if(!D[0]){out.push(p);return;}
 for(let j=i;j<types.length;j++){const t=types[j],a=sub(D,t.D);if(a[0]>=0n&&v+t.g.length<=16)walk(j,a,v+t.g.length,[...p,j]);}
}
walk(0,F(5n,2n),0,[]);
const ans=out.map(o=>o.map(i=>{const {g,y,e}=types[i];return {n:g.length,e,weights:y.map(z=>z.join("/")),edges:g.flatMap((r,i)=>r.flatMap((x,j)=>j>i&&x?[i+""+j]:[]))};}));
if(counts.join()!=="1,1,3,5,11,27,68,184"||types.length!==63||ans.length!==4)throw Error("graph census");

const B=ans.find(z=>z.length===1)[0];
if(B.weights.join()!=="7/8,3/8,1/2,1/2,5/8,5/8")throw Error("order");
const w=[7,3,4,4,5,5];
const masks=new Set(Array.from({length:64},(_,i)=>i).filter(i=>w.reduce((s,x,j)=>s+x*(i>>j&1),0)%8===4));
if(masks.size!==12||[...masks].some(a=>[...masks].some(b=>masks.has(a^b))))throw Error("triangle");
```
The enumeration is exhaustive because a nontrivial connected graph has either a cycle edge that can be removed while staying connected or a leaf that can be removed. Sorting the degrees and permuting within ties provides an exact isomorphism key; at nine or fewer vertices the adjacency mask is still an exact JS integer. The overlap graph reduction is only necessary, and the marked cuts are needed for exclusion.
