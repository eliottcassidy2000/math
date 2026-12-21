# Sharp palettes for orders five and seven in the linear three-shore model

Extend [Fermat's eight-color ℤ/3 hexagon](https://github.com/eliottcassidy2000/math/blob/13850037acd10cebb2650523ff116d6d2eba5768/research/fermat-gilbreath-linear-three-shore-torsion.md). Every unread inventory is one point of a partial Latin square: it chooses one color from each shore, with no repeated coordinate pair. The first palette realizing **ℤ/5 has 10 colors, split (3,3,4)**. The first realizing **ℤ/7 has 11 colors, split (3,4,4)**. The lower bounds exclude any torsion containing the named prime, not just cyclic torsion. This is a finite mask result, not a Gilbreath or prime-adjacency claim.

The order-five witness has eight triples:
```
010 021 102 111 123 203 212 220
```
With each shore's zero color gauged to zero, unit elimination leaves 2t+a₁=0 and t+3a₁=0, giving 5a₁=0. The exact reduced determinant is ±5. The order-seven witness has nine triples:
```
010 021 032 100 111 123 203 222 230
```
Its reduced determinant is ±7, hence cyclic order seven.

**Minimality and counts.** A one-color shore is torsion-free; with a two-color shore, Fermat's cycle bound gives order at most the smaller remaining shore, so cannot give either prime below the widths asserted here. For the thick shores, a smaller palette embeds in the largest tested palette by adding unused labels. The only thick check below ten is (3,3,3); below eleven it suffices to check (3,3,4). At eleven the other thick shape (3,3,5) has no 7-primary torsion. Rows are inventoried in lexicographic order, identifying only relabelings of the last shore by the order of first appearance, with earlier shore labels fixed. The full census gives:

- (3,3,4): 18 canonical masks have 5-primary torsion, all with eight triples and using every label. That is **432 named masks** for these ordered shores.
- (3,4,4): 48 canonical masks have 7-primary torsion, all with nine triples and using every label of the last shore. That is **1,152 named masks** for these ordered shores.

The rational ranks in the census are computed modulo 65521: no minor in the displayed tests has absolute value greater than 2⁹ by row norms and Hadamard's bound. This makes the modular comparison exact. Counts refer to presence of the indicated primary defect; exact cyclic groups for the given witnesses follow separately from the determinants.

## Exact replay

```js
function rk(A,p){let B=A.map(x=>x.map(z=>(z+p)%p)),r=0;for(let c=0;c<B[0]?.length;c++){let i=B.findIndex((x,i)=>i>=r&&x[c]);if(i<0)continue;[B[i],B[r]]=[B[r],B[i]];let u=B[r][c];for(let j=r+1;j<B.length;j++)if(B[j][c]){let v=B[j][c];for(let k=c;k<B[j].length;k++)B[j][k]=((u*B[j][k]-v*B[r][k])%p+p)%p;}r++;}return r;}
function test(a,b,c,p){let R=new Int32Array(a),C=new Int32Array(b),E=[],n=0,hit=null,dist={},counts={},examples={};let m=a+b+c-2;let rows=Array.from({length:a*b},(_,j)=>Array.from({length:c},(_,k)=>{let x=Array(m).fill(0);let i=Math.floor(j/b),l=j%b;if(i)x[i-1]=1;if(l)x[a-1+l-1]=1;if(k)x[a+b-2+k-1]=1;x[m-1]=-1;return x;}));
function f(i,q){if(i===a*b){n++;if(E.length<4)return;const M=E.map(([j,k])=>rows[j][k]);let r=rk(M,65521),s=rk(M,p);if(r>s){dist[E.length]=(dist[E.length]||0)+1;counts[q]=(counts[q]||0)+1;if(!examples[E.length])examples[E.length]=E.map(([j,k])=>[Math.floor(j/b),j%b,k]);}return;}let x=Math.floor(i/b),y=i%b;f(i+1,q);for(let z=0;z<Math.min(c,q+1);z++){let k=1<<z;if((R[x]|C[y])&k)continue;R[x]|=k;C[y]|=k;E.push([i,z]);f(i+1,Math.max(q,z+1));E.pop();R[x]^=k;C[y]^=k;}}
f(0,0);return {a,b,c,p,n,dist,counts,examples};}
const E5=[[0,1,0],[0,2,1],[1,0,2],[1,1,1],[1,2,3],[2,0,3],[2,1,2],[2,2,0]],E7=[[0,1,0],[0,2,1],[0,3,2],[1,0,0],[1,1,1],[1,2,3],[2,0,3],[2,2,2],[2,3,0]];
function det(E,a,b,c){
 const n=a+b+c-2,M=E.map(([i,j,k])=>{let x=Array(n).fill(0n);if(i)x[i-1]=1n;if(j)x[a+j-2]=1n;if(k)x[a+b+k-3]=1n;x[n-1]=-1n;return x;});
 let D=1n,sg=1n;
 for(let i=0;i<n-1;i++){
  const z=M.findIndex((a,k)=>k>=i&&a[i]);if(z<0)return 0n;
  if(z!==i){[M[z],M[i]]=[M[i],M[z]];sg=-sg;}
  const u=M[i][i];for(let x=i+1;x<n;x++){for(let y=i+1;y<n;y++){const v=u*M[x][y]-M[x][i]*M[i][y];if(v%D)throw Error("exact");M[x][y]=v/D;}M[x][i]=0n;}D=u;
 }
 const v=M[n-1][n-1]*sg;return v<0n?-v:v;
}
if(det(E5,3,3,4)!==5n||det(E7,3,4,4)!==7n)throw Error("witness");
let C=[[3,3,3,5],[3,3,4,5],[3,3,4,7],[3,3,5,7],[3,4,4,7]].map(x=>test(...x));
if(JSON.stringify(C.map(x=>[x.n,x.dist,x.counts]))!=='[[1980,{},{}],[5058,{"8":18},{"4":18}],[5058,{},{}],[7836,{},{}],[101905,{"9":48},{"4":48}]]')throw Error(JSON.stringify(C));

```
